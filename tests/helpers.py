from __future__ import annotations

from geffa.geffa import (
    CDSNode,
    ExonNode,
    GeneNode,
    MRNANode,
    Seq,
    SequenceRegion,
)


def make_coding_seq(
    codons: list[str] | None = None,
    prefix: str = "",
    suffix: str = "",
    strand: str = "+",
) -> str:
    """Build a contig sequence containing the given coding sequence.

    For negative strand, reverse-complements the coding sequence so that
    extracting it on the `-` strand yields `''.join(codons)`.
    """
    if codons is None:
        codons = ["ATG", "GCT", "AAA", "TAA"]
    cds_seq = "".join(codons)
    if strand == "-":
        cds_seq = str(Seq(cds_seq).reverse_complement())
    return prefix + cds_seq + suffix


def build_simple_gene(
    seqreg: SequenceRegion,
    gene_id: str = "gene1",
    mrna_id: str = "mrna1",
    exon_id: str = "exon1",
    cds_id: str = "cds1",
    start: int = 1,
    end: int = 12,
    strand: str = "+",
    phase: str = "0",
    with_exon: bool = True,
    with_cds: bool = True,
) -> tuple[GeneNode, MRNANode, ExonNode | None, CDSNode | None]:
    """Construct a gene -> mRNA -> (exon, CDS) hierarchy on `seqreg`."""
    gene = GeneNode(
        1, seqreg, "test", "gene", start, end, ".", strand, ".", f"ID={gene_id}"
    )
    mrna = MRNANode(
        2,
        seqreg,
        "test",
        "mRNA",
        start,
        end,
        ".",
        strand,
        ".",
        f"ID={mrna_id};Parent={gene_id}",
    )
    exon = None
    if with_exon:
        exon = ExonNode(
            3,
            seqreg,
            "test",
            "exon",
            start,
            end,
            ".",
            strand,
            ".",
            f"ID={exon_id};Parent={mrna_id}",
        )
    cds = None
    if with_cds:
        cds = CDSNode(
            4,
            seqreg,
            "test",
            "CDS",
            start,
            end,
            ".",
            strand,
            phase,
            f"ID={cds_id};Parent={mrna_id}",
        )
    return gene, mrna, exon, cds
