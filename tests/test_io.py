from __future__ import annotations

import pytest

from geffa.geffa import (
    GeneNode,
    GffFile,
    SequenceRegion,
)

from .helpers import build_simple_gene, make_coding_seq


class TestGffFileIOAndMerge:
    def test_getitem_lookup_and_key_error(self):
        gff = GffFile()
        sr1 = SequenceRegion("chr1", 1, 50)
        sr2 = SequenceRegion("chr2", 1, 50)
        g1 = GeneNode(1, sr1, "test", "gene", 1, 20, ".", "+", ".", "ID=g1")
        g2 = GeneNode(1, sr2, "test", "gene", 1, 20, ".", "+", ".", "ID=g2")
        gff.sequence_regions["chr1"] = sr1
        gff.sequence_regions["chr2"] = sr2

        assert gff["g1"] is g1
        assert gff["g2"] is g2
        with pytest.raises(KeyError, match="missing_id"):
            _ = gff["missing_id"]

    def test_merge_disjoint_and_overlapping(self, write_file):
        fa1 = write_file("a.fa", ">chr1\nATGGCTAAATAA\n")
        fa2 = write_file("b.fa", ">chr2\nATGGCTAAATAG\n")
        gff1 = GffFile(fasta_file=str(fa1))
        gff2 = GffFile(fasta_file=str(fa2))
        build_simple_gene(gff1.sequence_regions["chr1"], gene_id="g1", mrna_id="m1")
        build_simple_gene(gff2.sequence_regions["chr2"], gene_id="g2", mrna_id="m2")

        gff1.merge(gff2)
        assert set(gff1.sequence_regions.keys()) == {"chr1", "chr2"}
        assert gff1["g1"].sequence_region.name == "chr1"
        assert gff1["g2"].sequence_region.name == "chr2"

        # Merging again with overlapping region names must fail
        with pytest.raises(ValueError, match="overlap"):
            gff1.merge(gff2)

    def test_save_and_reload_round_trip_without_sequences(self, tmp_path):
        sr = SequenceRegion("chr1", 1, 50)
        build_simple_gene(sr, start=5, end=40, strand="+")
        # Empty region should be skipped in header/output
        empty_sr = SequenceRegion("chr_empty", 1, 20)
        gff = GffFile()
        gff.sequence_regions["chr1"] = sr
        gff.sequence_regions["chr_empty"] = empty_sr

        out_path = tmp_path / "out.gff"
        gff.save(str(out_path), include_sequences=False)
        text = out_path.read_text(encoding="utf-8")
        assert "##gff-version    3" in text
        assert "##sequence-region\tchr1\t1\t50" in text
        assert "chr_empty" not in text
        assert "##FASTA" not in text

        reloaded = GffFile(str(out_path))
        assert list(reloaded.sequence_regions.keys()) == ["chr1"]
        assert set(reloaded.sequence_regions["chr1"].node_registry.keys()) == {
            "gene1",
            "mrna1",
            "exon1",
            "cds1",
        }
        assert (reloaded["gene1"].start, reloaded["gene1"].end) == (5, 40)

    def test_save_and_reload_with_sequences_exact_multiple_of_80(self, tmp_path):
        # 160 bp sequence (exact multiple of 80) to verify no extra blank FASTA line
        codons = ["ATG"] + ["GCT"] * 51 + ["TAA"]  # 53 * 3 = 159 bp
        seq = make_coding_seq(codons, suffix="A", strand="+")
        assert len(seq) == 160

        sr = SequenceRegion("chr1", 1, 160, seq)
        build_simple_gene(sr, start=1, end=159, strand="+")
        gff = GffFile()
        gff.sequence_regions["chr1"] = sr

        out_path = tmp_path / "with_seq.gff"
        gff.save(str(out_path), include_sequences=True)
        raw = out_path.read_text(encoding="utf-8")
        fasta_section = raw.split("##FASTA\n", 1)[1]
        fasta_lines = fasta_section.splitlines()
        assert fasta_lines == [">chr1", seq[:80], seq[80:160]]

        reloaded = GffFile(str(out_path), postpone_validation=False)
        assert reloaded.sequence_regions["chr1"].sequence == seq
        assert reloaded["mrna1"].coding_sequence() == "".join(codons)
        assert reloaded.gather_issues() == {}

    def test_sequence_region_str_infers_end_from_features(self):
        sr = SequenceRegion("chr1", None, None)
        GeneNode(1, sr, "test", "gene", 1, 42, ".", "+", ".", "ID=g1")
        assert str(sr) == "##sequence-region\tchr1\t1\t42"


class TestKnownUnfixedBugs:
    @pytest.mark.xfail(
        reason="Known bug in SequenceRegion.trim_sequence (marked # BUG!!!! in source)"
    )
    def test_trim_sequence_deletes_overlapping_genes_and_shifts_downstream(self):
        seq = "A" * 100
        sr = SequenceRegion("chr1", 1, 100, seq)
        build_simple_gene(
            sr,
            gene_id="g_mid",
            mrna_id="m_mid",
            exon_id="e_mid",
            cds_id="c_mid",
            start=20,
            end=40,
        )
        build_simple_gene(
            sr,
            gene_id="g_after",
            mrna_id="m_after",
            exon_id="e_after",
            cds_id="c_after",
            start=60,
            end=80,
        )
        sr.trim_sequence(25, 35, delete_overlapping_features=True)
        assert "g_mid" not in sr.node_registry
        assert len(sr.sequence) == 89

    @pytest.mark.xfail(
        reason=(
            "Known bug in SequenceRegion.closest_node_of_type "
            "(direction='reverse' vs 'backward' and pre-filtering)"
        )
    )
    def test_closest_node_of_type_reverse_direction(self):
        sr = SequenceRegion("chr1", 1, 200)
        g1 = GeneNode(1, sr, "test", "gene", 10, 30, ".", "+", ".", "ID=g1")
        g2 = GeneNode(2, sr, "test", "gene", 60, 80, ".", "+", ".", "ID=g2")
        result = sr.closest_node_of_type(g2, node_types=["gene"], direction="reverse")
        assert result == [g1]
