"""
fasta_io.py
-------------
Reading a FASTA file sounds trivial, but doing it correctly is not: real
sequences wrap across many lines, and a single file can hold any number
of records. An earlier version of this tool read exactly two lines
(header + one sequence line) and would silently truncate anything
longer or multi-record. This version reads FASTA files properly using
Bio.SeqIO.parse(), which handles both cases correctly no matter how the
file is formatted.
"""

from pathlib import Path

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

DEFAULT_EXAMPLE = Path(__file__).resolve().parent.parent / "data" / "pPCP1_genes.fasta"


def read_fasta_records(path: Path | str) -> list[SeqRecord]:
    """
    Return every record in a FASTA file as a list of Bio.SeqRecord objects,
    regardless of how many lines each sequence spans or how many records
    the file contains.

    Raises FileNotFoundError with a clear message if the path doesn't
    exist, and ValueError if the file has no valid FASTA records at all
    (e.g. an empty file, or the wrong format) rather than failing with a
    cryptic index error deep inside the analysis code.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"No such FASTA file: {path}")

    records = list(SeqIO.parse(path, "fasta"))
    if not records:
        raise ValueError(
            f"{path} was read successfully but contained no FASTA records. "
            "Check that it starts with a '>' header line."
        )
    return records


if __name__ == "__main__":
    records = read_fasta_records(DEFAULT_EXAMPLE)
    print(f"Read {len(records)} records from {DEFAULT_EXAMPLE.name}:")
    for r in records:
        print(f"  {r.id:10s}  {len(r.seq):5d} bp   {r.description}")
