from __future__ import annotations

from geffa.geffa import (
    CDSNode,
    CDSOverlap,
    CodingSequenceContainsInternalStopCodons,
    ExonNode,
    GeneNode,
    GffFile,
    MRNANode,
    SequenceRegion,
)

from .helpers import build_simple_gene, make_coding_seq


def _gff_with_region(sr: SequenceRegion) -> GffFile:
    gff = GffFile()
    gff.sequence_regions[sr.name] = sr
    return gff


class TestAutomaticFixes:
    def test_fix_sequence_region_and_parent_bounds(self):
        sr = SequenceRegion("chr1", 10, 50)
        gene = GeneNode(1, sr, "test", "gene", 5, 55, ".", "+", ".", "ID=g1")
        mrna = MRNANode(2, sr, "test", "mRNA", 8, 52, ".", "+", ".", "ID=m1;Parent=g1")
        gff = _gff_with_region(sr)

        gff.validate()
        gff.fix_issues()

        assert (gene.start, gene.end) == (10, 50)
        assert (mrna.start, mrna.end) == (10, 50)
        assert gff.gather_issues() == {}

    def test_fix_child_outside_parent_extends_parent(self):
        sr = SequenceRegion("chr1", 1, 100)
        gene = GeneNode(1, sr, "test", "gene", 20, 40, ".", "+", ".", "ID=g1")
        mrna = MRNANode(2, sr, "test", "mRNA", 15, 45, ".", "+", ".", "ID=m1;Parent=g1")
        gff = _gff_with_region(sr)

        gff.validate()
        gff.fix_issues()

        assert (gene.start, gene.end) == (15, 45)
        assert (mrna.start, mrna.end) == (15, 45)
        assert gff.gather_issues() == {}

    def test_fix_cds_phase(self):
        seq = "ATGGC" + "NNNNN" + "TAAATAA"
        sr = SequenceRegion("chr1", 1, len(seq), seq)
        GeneNode(1, sr, "test", "gene", 1, len(seq), ".", "+", ".", "ID=g1")
        MRNANode(2, sr, "test", "mRNA", 1, len(seq), ".", "+", ".", "ID=m1;Parent=g1")
        CDSNode(3, sr, "test", "CDS", 1, 5, ".", "+", "0", "ID=c1;Parent=m1")
        c2 = CDSNode(4, sr, "test", "CDS", 11, 17, ".", "+", "2", "ID=c2;Parent=m1")
        gff = _gff_with_region(sr)

        gff.validate()
        gff.fix_issues()

        assert c2.phase == 1
        assert gff.gather_issues() == {}

    def test_fix_missing_start_codon_marks_pseudogene(self):
        seq = make_coding_seq(["CCC", "GCT", "AAA", "TAA"], strand="+")
        sr = SequenceRegion("chr1", 1, len(seq), seq)
        gene, mrna, exon, cds = build_simple_gene(sr, start=1, end=len(seq))
        gff = _gff_with_region(sr)

        gff.validate()
        gff.fix_issues()

        assert "pseudogene" in gene.attributes
        assert mrna.type == "transcript"
        assert "cds1" not in sr.node_registry
        assert "exon1" in sr.node_registry
        assert gff.gather_issues() == {}

    def test_fix_missing_stop_codon_extends_plus_strand(self):
        # CDS covers ATG GCT AAA (1..9);
        # downstream codons are GGG (10..12) and TAA (13..15)
        seq = "ATGGCTAAAGGGTAA"
        sr = SequenceRegion("chr1", 1, len(seq), seq)
        gene, mrna, exon, cds = build_simple_gene(sr, start=1, end=9, strand="+")
        assert cds is not None and exon is not None
        gff = _gff_with_region(sr)

        gff.validate()
        gff.fix_issues()

        assert (cds.start, cds.end) == (1, 15)
        assert (mrna.start, mrna.end) == (1, 15)
        assert (gene.start, gene.end) == (1, 15)
        assert (exon.start, exon.end) == (1, 15)
        assert mrna.coding_sequence() == "ATGGCTAAAGGGTAA"
        assert gff.gather_issues() == {}

    def test_fix_missing_stop_codon_extends_minus_strand(self):
        # Full sequence on - strand: ATG GCT AAA GGG TAA (15 bp)
        # Initial CDS is the first 9 bp of coding sequence -> coords 7..15 on + contig
        seq = make_coding_seq(["ATG", "GCT", "AAA", "GGG", "TAA"], strand="-")
        sr = SequenceRegion("chr1", 1, len(seq), seq)
        gene, mrna, exon, cds = build_simple_gene(sr, start=7, end=15, strand="-")
        assert cds is not None and exon is not None
        gff = _gff_with_region(sr)

        gff.validate()
        gff.fix_issues()

        assert (cds.start, cds.end) == (1, 15)
        assert (exon.start, exon.end) == (1, 15)
        assert mrna.coding_sequence() == "ATGGCTAAAGGGTAA"
        assert gff.gather_issues() == {}

    def test_fix_missing_stop_codon_marks_pseudo_when_none_nearby(self):
        # 40 codons with no stop codon anywhere
        seq = "ATG" + "GCT" * 39
        sr = SequenceRegion("chr1", 1, len(seq), seq)
        gene, mrna, _, _ = build_simple_gene(sr, start=1, end=12, strand="+")
        gff = _gff_with_region(sr)

        gff.validate()
        gff.fix_issues()

        assert "pseudogene" in gene.attributes
        assert mrna.type == "transcript"

    def test_fix_missing_stop_holds_off_when_internal_stop_present(self):
        # 10 codons, internal stop at codon 8 (27/30 = 0.9), no terminal stop anywhere
        codons = ["ATG"] + ["GCT"] * 7 + ["TAA", "GCT"]
        seq = make_coding_seq(codons, suffix="GCT" * 35, strand="+")
        sr = SequenceRegion("chr1", 1, len(seq), seq)
        gene, mrna, _, cds = build_simple_gene(sr, start=1, end=30, strand="+")
        assert cds is not None
        gff = _gff_with_region(sr)

        gff.validate()
        gff.fix_issues()

        # Should truncate at the internal stop rather than marking as pseudogene
        assert "pseudogene" not in gene.attributes
        assert (cds.start, cds.end) == (1, 27)
        assert gff.gather_issues() == {}

    def test_fix_internal_stop_truncates_plus_strand_within_10_percent(self):
        # 10 codons total (30 bp); internal stop at index 8 (27/30 = 0.9 >= 0.9)
        codons = ["ATG"] + ["GCT"] * 7 + ["TAA", "TAA"]
        seq = make_coding_seq(codons, strand="+")
        sr = SequenceRegion("chr1", 1, len(seq), seq)
        gene, mrna, _, cds = build_simple_gene(sr, start=1, end=len(seq), strand="+")
        assert cds is not None
        gff = _gff_with_region(sr)

        gff.validate()
        gff.fix_issues()

        assert "pseudogene" not in gene.attributes
        assert (cds.start, cds.end) == (1, 27)
        assert mrna.coding_sequence() == "".join(codons[:9])
        assert gff.gather_issues() == {}

    def test_fix_internal_stop_truncates_minus_strand_within_10_percent(self):
        codons = ["ATG"] + ["GCT"] * 7 + ["TAA", "TAA"]
        seq = make_coding_seq(codons, strand="-")
        sr = SequenceRegion("chr1", 1, len(seq), seq)
        gene, mrna, _, cds = build_simple_gene(sr, start=1, end=len(seq), strand="-")
        assert cds is not None
        gff = _gff_with_region(sr)

        gff.validate()
        gff.fix_issues()

        assert "pseudogene" not in gene.attributes
        assert (cds.start, cds.end) == (4, 30)
        assert mrna.coding_sequence() == "".join(codons[:9])
        assert gff.gather_issues() == {}

    def test_fix_internal_stop_marks_pseudo_when_truncation_exceeds_10_percent(self):
        # 10 codons, internal stop at index 3 (4th codon -> 12/30 = 0.4 < 0.9)
        codons = ["ATG", "GCT", "GCT", "TAA"] + ["GCT"] * 5 + ["TAA"]
        seq = make_coding_seq(codons, strand="+")
        sr = SequenceRegion("chr1", 1, len(seq), seq)
        gene, _, _, _ = build_simple_gene(sr, start=1, end=len(seq), strand="+")
        gff = _gff_with_region(sr)

        gff.validate()
        gff.fix_issues()

        assert "pseudogene" in gene.attributes
        assert gff.gather_issues() == {}

    def test_fix_internal_stop_multi_cds_leaves_issue_unfixed(self):
        # 10 codons split across 2 CDSs with internal stop at codon index 8 (90% length)
        c1_seq = "ATG" + "GCT" * 5  # 18 bp (6 codons)
        c2_seq = "GCT" * 2 + "TAA" + "TAA"  # 12 bp (4 codons)
        seq = c1_seq + "NNNNN" + c2_seq
        sr = SequenceRegion("chr1", 1, len(seq), seq)
        GeneNode(1, sr, "test", "gene", 1, len(seq), ".", "+", ".", "ID=g1")
        mrna = MRNANode(
            2, sr, "test", "mRNA", 1, len(seq), ".", "+", ".", "ID=m1;Parent=g1"
        )
        CDSNode(3, sr, "test", "CDS", 1, 18, ".", "+", "0", "ID=c1;Parent=m1")
        CDSNode(4, sr, "test", "CDS", 24, 35, ".", "+", "0", "ID=c2;Parent=m1")
        gff = _gff_with_region(sr)

        gff.validate()
        # fix_issues catches NotImplementedError gracefully
        gff.fix_issues()
        issues = gff.gather_issues()
        assert any(
            isinstance(i, CodingSequenceContainsInternalStopCodons) for i in mrna.issues
        )
        assert "CodingSequenceContainsInternalStopCodons" in issues

    def test_fix_exon_extended_to_contain_cds(self):
        seq = make_coding_seq(["ATG", "GCT", "AAA", "TAA"])
        sr = SequenceRegion("chr1", 1, len(seq), seq)
        GeneNode(1, sr, "test", "gene", 1, 12, ".", "+", ".", "ID=g1")
        MRNANode(2, sr, "test", "mRNA", 1, 12, ".", "+", ".", "ID=m1;Parent=g1")
        exon = ExonNode(3, sr, "test", "exon", 3, 10, ".", "+", ".", "ID=e1;Parent=m1")
        CDSNode(4, sr, "test", "CDS", 1, 12, ".", "+", "0", "ID=c1;Parent=m1")
        gff = _gff_with_region(sr)

        gff.validate()
        gff.fix_issues()

        assert (exon.start, exon.end) == (1, 12)
        assert gff.gather_issues() == {}

    def test_fix_cds_overlap_is_not_implemented_and_handled(self):
        sr = SequenceRegion("chr1", 1, 50)
        build_simple_gene(
            sr, gene_id="g1", mrna_id="m1", exon_id="e1", cds_id="c1", start=1, end=20
        )
        build_simple_gene(
            sr, gene_id="g2", mrna_id="m2", exon_id="e2", cds_id="c2", start=15, end=35
        )
        gff = _gff_with_region(sr)
        gff.validate()
        gff.fix_issues()
        issues = gff.gather_issues()
        assert "CDSOverlap" in issues
        assert all(isinstance(i, CDSOverlap) for i in issues["CDSOverlap"])
