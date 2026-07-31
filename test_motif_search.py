"""
motif_search.py
------------------
Two things:

1. A generic, reusable motif finder that works on any sequence + any
   motif (case-insensitive, literal match, returns 1-based biological
   positions).
2. A specific real-biology search for a Shine-Dalgarno-like ribosome
   binding site immediately upstream of a gene's start codon - this is
   what the worked example in scripts/shine_dalgarno_demo.py uses.

Why Shine-Dalgarno? In bacteria, the ribosome finds where to start
translating largely by recognising a short purine-rich sequence a few
bases upstream of the start codon (classically summarised as AGGAGG,
though real instances are shorter and more variable - GGAG or AGGAG is
already a recognisable core match). It's a real, well-established
signal, and a genuinely useful thing for a FASTA analysis tool to be
able to look for.
"""

from Bio.Seq import Seq

SHINE_DALGARNO_VARIANTS = ["AGGAGG", "GGAGG", "AGGAG", "GGAG"]


def find_motif_positions(seq, motif: str) -> list[int]:
    """
    Return every 1-based position where `motif` occurs in `seq`
    (case-insensitive, overlapping matches included).
    """
    seq_str = str(seq).upper()
    motif = motif.upper()
    if not motif:
        return []

    positions = []
    for i in range(len(seq_str) - len(motif) + 1):
        if seq_str[i:i + len(motif)] == motif:
            positions.append(i + 1)  # 1-based, standard in biology
    return positions


def upstream_region(genome_seq, start: int, end: int, strand: int, window: int = 20) -> str:
    """
    Return the `window` bases immediately upstream of a feature's start
    codon, already correctly oriented regardless of strand.

    start/end: 0-based, half-open coordinates (Python/Biopython convention).
    strand: +1 or -1.
    """
    if strand == 1:
        region_start = max(0, start - window)
        return str(genome_seq[region_start:start])
    else:
        region = genome_seq[end:end + window]
        return str(Seq(str(region)).reverse_complement())


def find_shine_dalgarno(upstream_seq: str) -> list[str]:
    """Which Shine-Dalgarno consensus variants (if any) appear in this upstream region."""
    upstream_seq = upstream_seq.upper()
    return [variant for variant in SHINE_DALGARNO_VARIANTS if variant in upstream_seq]


if __name__ == "__main__":
    from fasta_io import read_fasta_records, DEFAULT_EXAMPLE

    for record in read_fasta_records(DEFAULT_EXAMPLE):
        positions = find_motif_positions(record.seq, "GAATTC")  # EcoRI site
        if positions:
            print(f"{record.id:8s} EcoRI site (GAATTC) found at position(s): {positions}")
