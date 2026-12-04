from __future__ import annotations

import pytest

from geffa.geffa import (
    CDSNode,
    CDSOverlap,
    CDSPhaseIncorrectIssue,
    CodingSequenceContainsInternalStopCodons,
    CodingSequenceEndIsNotStopCodon,
    CodingSequenceStartIsNotStartCodon,
    ExonDoesNotContainCDSCompletely,
    ExonNode,
    FeatureEndRightOfParentIssue,
    FeatureEndRightOfSequenceRegionEnd,
    FeatureStartLeftOfParentIssue,
    FeatureStartLeftOfSequenceRegionStart,
    FivePrimeUTRNode,
    GeneNode,
    GffFile,
    MRNANode,
    NcRNANode,
    PASNode,
    SequenceRegion,
    SLASNode,
    ThreePrimeUTRNode,
)

from .helpers import build_simple_gene, make_coding_seq


def _gff_with_region(sr: SequenceRegion) -> GffFile:
    gff = GffFile()
    gff.sequence_regions[sr.name] = sr
    return gff


class TestValidationIssues:
    def test_valid_gene_has_no_issues(self):
        for strand in ("+", "-"):
            for start_codon in ("ATG", "TTG", "CTG"):
                for stop_codon in ("TAA", "TAG", "TGA"):
                    seq = make_coding_seq(
                        [start_codon, "GCT", "AAA", stop_codon], strand=strand
                    )
                    sr = SequenceRegion("chr1", 1, len(seq), seq)
                    build_simple_gene(sr, start=1, end=len(seq), strand=strand)
                    gff = _gff_with_region(sr)
                    assert gff.gather_issues() == {}
                    assert "No issues found." in gff.validation_report()

    def test_boundary_issues_and_issue_str_formatting(self):
        sr = SequenceRegion("chr1", 10, 50)
        gene = GeneNode(5, sr, "test", "gene", 5, 55, ".", "+", ".", "ID=g1")
        mrna = MRNANode(6, sr, "test", "mRNA", 3, 60, ".", "+", ".", "ID=m1;Parent=g1")
        gff = _gff_with_region(sr)

        issues = gff.gather_issues()
        assert "FeatureStartLeftOfSequenceRegionStart" in issues
        assert "FeatureEndRightOfSequenceRegionEnd" in issues
        assert "FeatureStartLeftOfParentIssue" in issues
        assert "FeatureEndRightOfParentIssue" in issues

        # Verify Issue.__str__ interpolates line number and message
        gene_start_issue = next(
            i
            for i in gene.issues
            if isinstance(i, FeatureStartLeftOfSequenceRegionStart)
        )
        rendered = str(gene_start_issue)
        assert "(line 5):" in rendered
        assert "Feature start (5)" in rendered
        assert "(chr1: 10)." in rendered

        gene_end_issue = next(
            i for i in gene.issues if isinstance(i, FeatureEndRightOfSequenceRegionEnd)
        )
        assert "(chr1: 50)." in str(gene_end_issue)

        assert any(isinstance(i, FeatureStartLeftOfParentIssue) for i in mrna.issues)
        assert any(isinstance(i, FeatureEndRightOfParentIssue) for i in mrna.issues)

        report = gff.validation_report()
        assert "#### FeatureStartLeftOfParentIssue ####" in report
        assert " * FeatureStartLeftOfParentIssue: 1 found" in report

    def test_cds_phase_incorrect_issue(self):
        seq = "ATGGC" + "NNNNN" + "TAAATAA"
        sr = SequenceRegion("chr1", 1, len(seq), seq)
        gene = GeneNode(1, sr, "test", "gene", 1, len(seq), ".", "+", ".", "ID=g1")
        mrna = MRNANode(
            2, sr, "test", "mRNA", 1, len(seq), ".", "+", ".", "ID=m1;Parent=g1"
        )
        CDSNode(3, sr, "test", "CDS", 1, 5, ".", "+", "0", "ID=c1;Parent=m1")
        # Phase should be 1, intentionally set to 0
        CDSNode(4, sr, "test", "CDS", 11, 17, ".", "+", "0", "ID=c2;Parent=m1")

        gene._validate()
        phase_issues = [i for i in mrna.issues if isinstance(i, CDSPhaseIncorrectIssue)]
        assert len(phase_issues) == 1
        assert phase_issues[0].correct_phase == 1
        assert "should be 1." in str(phase_issues[0])

        # With pseudogene attribute on parent gene
        gene.attributes["pseudogene"] = "unknown"
        assert "can be ignored - parent gene is pseudogene" in str(phase_issues[0])

    def test_coding_sequence_codon_issues(self):
        # No start codon, internal stop codon, no terminal stop codon
        seq = make_coding_seq(["CCC", "TAA", "AAA", "GGG"], strand="+")
        sr = SequenceRegion("chr1", 1, len(seq), seq)
        _, mrna, _, _ = build_simple_gene(sr, start=1, end=len(seq))
        gff = _gff_with_region(sr)
        issues = gff.gather_issues()

        assert "CodingSequenceStartIsNotStartCodon" in issues
        assert "CodingSequenceEndIsNotStopCodon" in issues
        assert "CodingSequenceContainsInternalStopCodons" in issues
        assert any(
            isinstance(i, CodingSequenceStartIsNotStartCodon) for i in mrna.issues
        )
        assert any(isinstance(i, CodingSequenceEndIsNotStopCodon) for i in mrna.issues)
        assert any(
            isinstance(i, CodingSequenceContainsInternalStopCodons) for i in mrna.issues
        )

    def test_exon_does_not_contain_cds_completely(self):
        seq = make_coding_seq(["ATG", "GCT", "AAA", "TAA"])
        sr = SequenceRegion("chr1", 1, len(seq), seq)
        gene = GeneNode(1, sr, "test", "gene", 1, 12, ".", "+", ".", "ID=g1")
        mrna = MRNANode(2, sr, "test", "mRNA", 1, 12, ".", "+", ".", "ID=m1;Parent=g1")
        ExonNode(3, sr, "test", "exon", 3, 10, ".", "+", ".", "ID=e1;Parent=m1")
        CDSNode(4, sr, "test", "CDS", 1, 12, ".", "+", "0", "ID=c1;Parent=m1")

        gene._validate()
        assert any(isinstance(i, ExonDoesNotContainCDSCompletely) for i in mrna.issues)

    def test_cds_overlap_detected(self):
        sr = SequenceRegion("chr1", 1, 50)
        _, _, _, c1 = build_simple_gene(
            sr, gene_id="g1", mrna_id="m1", exon_id="e1", cds_id="c1", start=1, end=20
        )
        _, _, _, c2 = build_simple_gene(
            sr, gene_id="g2", mrna_id="m2", exon_id="e2", cds_id="c2", start=15, end=35
        )
        assert c1 is not None and c2 is not None
        sr.validate()
        assert any(isinstance(i, CDSOverlap) for i in c1.issues)
        assert any(isinstance(i, CDSOverlap) for i in c2.issues)
        assert "overlaps another CDS c2" in str(c1.issues[0])


class TestMetadataValidationErrors:
    def test_invalid_phases_raise_value_error(self):
        sr = SequenceRegion("chr1", 1, 50)
        g = GeneNode(1, sr, "test", "gene", 1, 20, ".", "+", "0", "ID=g1")
        with pytest.raises(ValueError, match="Phase"):
            g.validate()

        g.phase = "."
        m = MRNANode(2, sr, "test", "mRNA", 1, 20, ".", "+", "0", "ID=m1;Parent=g1")
        with pytest.raises(ValueError, match="Phase"):
            m.validate()

        m.phase = "."
        e = ExonNode(3, sr, "test", "exon", 1, 20, ".", "+", "0", "ID=e1;Parent=m1")
        with pytest.raises(ValueError, match="Phase"):
            e.validate()

        c = CDSNode(4, sr, "test", "CDS", 1, 20, ".", "+", ".", "ID=c1;Parent=m1")
        with pytest.raises(ValueError, match="Phase"):
            c.validate()

        u5 = FivePrimeUTRNode(
            5, sr, "test", "five_prime_UTR", 1, 5, ".", "+", "0", "ID=u5;Parent=m1"
        )
        with pytest.raises(ValueError, match="Phase"):
            u5.validate()

        u3 = ThreePrimeUTRNode(
            6, sr, "test", "three_prime_UTR", 15, 20, ".", "+", "0", "ID=u3;Parent=m1"
        )
        with pytest.raises(ValueError, match="Phase"):
            u3.validate()

    def test_invalid_parent_types_and_site_lengths(self):
        sr = SequenceRegion("chr1", 1, 50)
        g = GeneNode(1, sr, "test", "gene", 1, 20, ".", "+", ".", "ID=g1")
        MRNANode(2, sr, "test", "mRNA", 1, 20, ".", "+", ".", "ID=m1;Parent=g1")

        bad_nc = NcRNANode(
            3, sr, "test", "ncRNA", 1, 20, ".", "+", ".", "ID=n1;Parent=m1"
        )
        with pytest.raises(ValueError, match="parent needs to be gene"):
            bad_nc.validate()

        bad_exon = ExonNode(
            4, sr, "test", "exon", 1, 20, ".", "+", ".", "ID=e1;Parent=g1"
        )
        with pytest.raises(ValueError, match="parent needs to be an RNA"):
            bad_exon.validate()

        bad_cds = CDSNode(5, sr, "test", "CDS", 1, 20, ".", "+", "0", "ID=c1;Parent=g1")
        with pytest.raises(ValueError, match="parent needs to be mRNA"):
            bad_cds.validate()

        bad_slas = SLASNode(
            6, sr, "test", "SLAS", 1, 3, ".", "+", ".", "ID=s1;Parent=g1"
        )
        with pytest.raises(ValueError, match="length 2"):
            bad_slas.validate()

        bad_pas = PASNode(7, sr, "test", "PAS", 1, 2, ".", "+", ".", "ID=p1;Parent=g1")
        with pytest.raises(ValueError, match="length 1"):
            bad_pas.validate()

        # Verify gene itself rejects Parent attribute on validate
        g.attributes["Parent"] = "something"
        with pytest.raises(ValueError, match='"Parent" attribute'):
            g.validate()
