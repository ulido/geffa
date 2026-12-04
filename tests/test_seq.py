from __future__ import annotations

import geffa
from geffa.geffa import (
    CODON_TRANSLATION_TABLE,
    START_CODONS,
    STOP_CODONS,
    GffFile,
    Seq,
    _parse_fasta,
    _read_fasta_file,
)


def test_package_exports():
    assert geffa.GffFile is GffFile
    assert geffa.START_CODONS is START_CODONS
    assert geffa.STOP_CODONS is STOP_CODONS


def test_seq_reverse_complement():
    seq = Seq("ATGCGTA")
    rc = seq.reverse_complement()
    assert isinstance(rc, Seq)
    assert rc == "TACGCAT"
    assert rc.reverse_complement() == seq


def test_seq_reverse_complement_empty():
    assert Seq("").reverse_complement() == ""


def test_seq_slicing_returns_seq():
    seq = Seq("ATGCGTAA")
    sliced = seq[1:5]
    assert isinstance(sliced, Seq)
    assert sliced == "TGCG"
    assert isinstance(seq[0], Seq)
    assert seq[0] == "A"


def test_codon_tables():
    assert len(CODON_TRANSLATION_TABLE) == 64
    assert CODON_TRANSLATION_TABLE["ATG"] == "M"
    for codon in STOP_CODONS:
        assert CODON_TRANSLATION_TABLE[codon] == "*"
    for codon in START_CODONS:
        assert codon in CODON_TRANSLATION_TABLE


def test_parse_fasta_single_and_multiline():
    fasta = ">chr1 chromosome 1\nATGC\nGTAA\n>chr2\nCCCCGGGG\n"
    contigs = _parse_fasta(fasta)
    assert set(contigs.keys()) == {"chr1", "chr2"}
    assert isinstance(contigs["chr1"], Seq)
    assert contigs["chr1"] == "ATGCGTAA"
    assert contigs["chr2"] == "CCCCGGGG"


def test_read_fasta_file(write_file):
    fasta_path = write_file("test.fa", ">contigA desc\nAAAA\nTTTT\n")
    contigs = _read_fasta_file(fasta_path)
    assert contigs == {"contigA": Seq("AAAATTTT")}
