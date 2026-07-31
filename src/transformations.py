"""
transformations.py
---------------------
Transcription, reverse complement, and translation. An earlier version
of this tool reimplemented reverse complement with a hand-written A/T/G/C
dictionary lookup - which crashes with a KeyError the moment a real
sequence contains an ambiguity code like N. Bio.Seq already implements
this correctly (it knows the full IUPAC ambiguity alphabet), so we use
it directly instead of re-inventing it.
"""

from Bio.Seq import Seq

# NCBI genetic code table 11: Bacterial, Archaeal and Plant Plastid.
# Using the wrong table is a real, easy-to-miss bug - see the README and
# the sister project (DNA-Analyzer-v2) for a worked example of exactly
# this mistake and how to catch it.
BACTERIAL_CODON_TABLE = 11


def transcribe(seq) -> str:
    return str(Seq(str(seq)).transcribe())


def reverse_complement(seq) -> str:
    return str(Seq(str(seq)).reverse_complement())


def translate(seq, table: int = BACTERIAL_CODON_TABLE, cds: bool = False) -> str:
    """
    Translate a DNA sequence to protein.

    table: which NCBI genetic code table to use. Defaults to the
        bacterial table (11) since the bundled example data is bacterial;
        pass table=1 for the standard/eukaryotic table if analysing a
        eukaryotic sequence.
    cds: if True, treats the input as a complete coding sequence and
        applies the "first codon is always Met, even for an alternative
        start codon like GTG/TTG" rule. Falls back to a plain
        to_stop=True translation if the sequence doesn't satisfy the
        strict checks cds=True requires (e.g. a partial fragment).
    """
    s = Seq(str(seq))
    if cds:
        try:
            return str(s.translate(table=table, cds=True))
        except Exception:
            pass
    return str(s.translate(table=table, to_stop=True))


if __name__ == "__main__":
    from fasta_io import read_fasta_records, DEFAULT_EXAMPLE

    for record in read_fasta_records(DEFAULT_EXAMPLE):
        protein = translate(record.seq, cds=True)
        print(f"{record.id:8s} {len(record.seq):5d} bp -> {len(protein):4d} aa   {protein[:40]}...")
