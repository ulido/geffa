from __future__ import annotations

import logging

import pytest

from geffa.geffa import (
    GeneNode,
    GenericNode,
    GffFile,
    MRNANode,
    SequenceRegion,
)


class TestSequenceRegionInitAndRegistry:
    def test_invalid_name_and_coords(self):
        with pytest.raises(ValueError, match="valid string"):
            SequenceRegion("", 1, 10)
        with pytest.raises(ValueError, match="valid string"):
            SequenceRegion("chr 1", 1, 10)
        with pytest.raises(ValueError, match="valid string"):
            SequenceRegion(123, 1, 10)  # type: ignore[arg-type]
        with pytest.raises(ValueError, match="Start needs to come before end"):
            SequenceRegion("chr1", 20, 10)

    def test_start_none_defaults_to_one(self):
        sr_with_end = SequenceRegion("chr1", None, 50)
        assert (sr_with_end.start, sr_with_end.end) == (1, 50)

        sr_with_seq = SequenceRegion("chr2", None, None, "ATGCGT")
        assert (sr_with_seq.start, sr_with_seq.end) == (1, 6)

    def test_sequence_fixes_mismatched_end(self):
        sr = SequenceRegion("chr1", 1, 999, "ATGC")
        assert sr.end == 4

    def test_add_node_foreign_region_raises(self):
        sr1 = SequenceRegion("chr1", 1, 100)
        sr2 = SequenceRegion("chr2", 1, 100)
        gene = GeneNode(1, sr1, "test", "gene", 1, 10, ".", "+", ".", "ID=g1")
        with pytest.raises(ValueError, match="doesn't belong"):
            sr2.add_node(gene)

    def test_duplicate_node_id_is_discarded(self, caplog):
        sr = SequenceRegion("chr1", 1, 100)
        g1 = GeneNode(1, sr, "test", "gene", 1, 20, ".", "+", ".", "ID=g1")
        m1 = MRNANode(2, sr, "test", "mRNA", 1, 20, ".", "+", ".", "ID=m1;Parent=g1")
        with caplog.at_level(logging.WARNING, logger="parseGFF3"):
            GeneNode(3, sr, "test", "gene", 30, 50, ".", "+", ".", "ID=g1")
            MRNANode(4, sr, "test", "mRNA", 5, 15, ".", "+", ".", "ID=m1;Parent=g1")

        assert sr.node_registry["g1"] is g1
        assert sr.node_registry["m1"] is m1
        assert g1.children == [m1]
        assert "Discarding this node" in caplog.text

    def test_nodes_of_type(self):
        sr = SequenceRegion("chr1", 1, 100)
        g1 = GeneNode(1, sr, "test", "gene", 1, 20, ".", "+", ".", "ID=g1")
        m1 = MRNANode(2, sr, "test", "mRNA", 1, 20, ".", "+", ".", "ID=m1;Parent=g1")
        assert sr.nodes_of_type(GeneNode) == [g1]
        assert sr.nodes_of_type(MRNANode) == [m1]
        assert sr.nodes_of_type() == [g1, m1]


class TestGffFileParsing:
    def test_empty_and_fasta_only_init(self, write_file):
        empty = GffFile()
        assert empty.sequence_regions == {}

        fa = write_file("contigs.fa", ">chr1\nATGGCTAAATAA\n")
        gff = GffFile(fasta_file=str(fa))
        assert list(gff.sequence_regions.keys()) == ["chr1"]
        assert gff.sequence_regions["chr1"].sequence == "ATGGCTAAATAA"
        assert (
            gff.sequence_regions["chr1"].start,
            gff.sequence_regions["chr1"].end,
        ) == (1, 12)

    def test_load_gff_with_embedded_fasta_and_whitespace_attrs(self, write_file):
        gff_text = (
            "##gff-version 3\n"
            "##sequence-region chr1 1 12\n"
            "# A comment line\n"
            "chr1\ttest\tgene\t1\t12\t.\t+\t.\tID=g1;Note=a gene with spaces\n"
            "chr1\ttest\tmRNA\t1\t12\t.\t+\t.\tID=m1;Parent=g1\n"
            "chr1\ttest\tCDS\t1\t12\t.\t+\t0\tID=c1;Parent=m1\n"
            "##FASTA\n"
            ">chr1\n"
            "ATGGCTAAATAA\n"
        )
        path = write_file("combined.gff", gff_text)
        gff = GffFile(str(path), postpone_validation=False)
        assert gff["g1"].attributes["Note"] == "a gene with spaces"
        assert gff["m1"].protein_sequence() == "MAK*"
        assert gff.gather_issues() == {}

    def test_external_fasta_overrides_embedded_fasta(self, write_file, caplog):
        gff_text = (
            "##gff-version 3\n"
            "##sequence-region chr1 1 12\n"
            "chr1\ttest\tgene\t1\t12\t.\t+\t.\tID=g1\n"
            "##FASTA\n"
            ">chr1\n"
            "AAAAAAAAAAAA\n"
        )
        gff_path = write_file("embedded.gff", gff_text)
        fa_path = write_file("ext.fa", ">chr1\nATGGCTAAATAA\n")

        with caplog.at_level(logging.WARNING, logger="parseGFF3"):
            gff = GffFile(str(gff_path), fasta_file=str(fa_path))
        assert gff.sequence_regions["chr1"].sequence == "ATGGCTAAATAA"
        assert "Using the external data" in caplog.text

    def test_fasta_gff_coordinate_mismatch_keeps_fasta_int_coords(
        self, write_file, caplog
    ):
        gff_text = (
            "##gff-version 3\n"
            "##sequence-region chr1 1 100\n"
            "chr1\ttest\tgene\t1\t12\t.\t+\t.\tID=g1\n"
            "##FASTA\n"
            ">chr1\n"
            "ATGGCTAAATAA\n"
        )
        path = write_file("mismatch.gff", gff_text)
        with caplog.at_level(logging.WARNING, logger="parseGFF3"):
            gff = GffFile(str(path), postpone_validation=False)

        sr = gff.sequence_regions["chr1"]
        assert sr.start == 1 and isinstance(sr.start, int)
        assert sr.end == 12 and isinstance(sr.end, int)
        assert "Using the FASTA start and end" in caplog.text

    def test_last_line_without_trailing_newline(self, write_file):
        gff_text = (
            "##gff-version 3\n"
            "##sequence-region chr1 1 20\n"
            "chr1\ttest\tgene\t1\t12\t.\t+\t.\tID=gene_eof"
        )
        path = write_file("no_newline.gff", gff_text)
        gff = GffFile(str(path))
        assert "gene_eof" in gff.sequence_regions["chr1"].node_registry

    def test_unknown_sequence_region_auto_created(self, write_file, caplog):
        gff_text = "##gff-version 3\nchr_new\ttest\tgene\t1\t12\t.\t+\t.\tID=g1\n"
        path = write_file("auto_sr.gff", gff_text)
        with caplog.at_level(logging.WARNING, logger="parseGFF3"):
            gff = GffFile(str(path))
        assert "chr_new" in gff.sequence_regions
        assert "Unknown sequence region ID" in caplog.text

    def test_extra_feature_types_preserved(self, write_file):
        gff_text = (
            "##gff-version 3\n"
            "##sequence-region chr1 1 50\n"
            "chr1\ttest\tprotein_coding_gene\t1\t20\t.\t+\t.\tID=g1\n"
            "chr1\ttest\ttranscript\t1\t20\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\ttest\tncRNA_gene\t30\t45\t.\t+\t.\tID=g2\n"
        )
        path = write_file("extra.gff", gff_text)
        gff = GffFile(str(path))
        assert isinstance(gff["g1"], GeneNode)
        assert gff["g1"].extra_feature_type == "protein_coding_gene"
        assert isinstance(gff["t1"], MRNANode)
        assert gff["t1"].extra_feature_type == "transcript"
        assert isinstance(gff["g2"], GeneNode)
        assert gff["g2"].extra_feature_type == "ncRNA_gene"
        assert "protein_coding_gene" in str(gff)
        assert "transcript" in str(gff)
        assert "ncRNA_gene" in str(gff)

    def test_unknown_feature_type_handling(self, write_file):
        gff_text = (
            "##gff-version 3\n"
            "##sequence-region chr1 1 50\n"
            "chr1\ttest\trepeat_region\t1\t20\t.\t+\t.\tID=r1\n"
        )
        path = write_file("unknown.gff", gff_text)

        with pytest.raises(ValueError, match="Unknown feature type"):
            GffFile(str(path), ignore_unknown_feature_types=False)

        gff = GffFile(str(path), ignore_unknown_feature_types=True)
        node = gff["r1"]
        assert isinstance(node, GenericNode)
        assert node.type == "repeat_region"

    def test_malformed_line_raises(self, write_file):
        gff_text = "##gff-version 3\nchr1\ttest\tgene\t1\t10\n"
        path = write_file("bad.gff", gff_text)
        with pytest.raises(ValueError, match="Malformatted line"):
            GffFile(str(path))
