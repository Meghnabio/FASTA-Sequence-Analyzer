"""
sequence_stats.py
--------------------
Basic composition statistics: nucleotide counts, GC content, AT content,
GC skew. Real sequences occasionally contain IUPAC ambiguity codes
(N, R, Y, etc.) instead of a clean A/C/G/T - these functions count them
separately instead of crashing or silently mis-counting them as one of
the four standard bases.
"""

from collections import Counter

STANDARD_BASES = "ACGT"


def nucleotide_counts(seq) -> dict:
    """
    Count each standard base plus a catch-all "other" count for any
    ambiguity codes. Case-insensitive.
    """
    seq_str = str(seq).upper()
    counts = Counter(seq_str)
    result = {base: counts.get(base, 0) for base in STANDARD_BASES}
    result["other"] = sum(v for k, v in counts.items() if k not in STANDARD_BASES)
    return result


def gc_content(seq) -> float:
    """
    GC content as a percentage, computed over the standard A/C/G/T bases
    only (ambiguous positions are excluded from the denominator rather
    than silently treated as A/T or G/C).
    """
    counts = nucleotide_counts(seq)
    standard_total = sum(counts[b] for b in STANDARD_BASES)
    if standard_total == 0:
        return 0.0
    return 100 * (counts["G"] + counts["C"]) / standard_total


def at_content(seq) -> float:
    return 100 - gc_content(seq) if str(seq) else 0.0


def gc_skew(seq) -> float:
    """
    (G - C) / (G + C). Returns 0.0 for a sequence with no G or C at all,
    rather than raising a ZeroDivisionError.
    """
    counts = nucleotide_counts(seq)
    g, c = counts["G"], counts["C"]
    if (g + c) == 0:
        return 0.0
    return (g - c) / (g + c)


if __name__ == "__main__":
    from fasta_io import read_fasta_records, DEFAULT_EXAMPLE

    for record in read_fasta_records(DEFAULT_EXAMPLE):
        counts = nucleotide_counts(record.seq)
        print(f"{record.id:8s} GC%={gc_content(record.seq):5.1f}  "
              f"AT%={at_content(record.seq):5.1f}  skew={gc_skew(record.seq):+.3f}  {counts}")
