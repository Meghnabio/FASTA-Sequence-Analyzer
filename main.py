"""
main.py
---------
FASTA Sequence Analyzer v2 - a general-purpose command-line tool for
analysing any FASTA file: nucleotide composition, GC/AT content, GC
skew, transcription, reverse complement, translation, and motif search.

Runs non-interactively with command-line arguments (so it can be scripted
or tested), with sensible defaults so it also works with zero arguments:

    python main.py
    python main.py --file my_sequences.fasta --motif GAATTC
    python main.py --file my_sequences.fasta --table 1   # eukaryotic code

With no --file given, it runs on the real bundled example: the 10 real
genes of NC_005816.1 (the same Yersinia pestis plasmid used in my other
project, this time analysed as a genuine multi-record FASTA batch).
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))

from fasta_io import read_fasta_records, DEFAULT_EXAMPLE      # noqa: E402
from sequence_stats import (                                    # noqa: E402
    nucleotide_counts, gc_content, at_content, gc_skew,
)
from transformations import transcribe, reverse_complement, translate  # noqa: E402
from motif_search import find_motif_positions                   # noqa: E402
import visualize                                                 # noqa: E402


def parse_args():
    parser = argparse.ArgumentParser(description="Analyse a FASTA file.")
    parser.add_argument("--file", type=Path, default=DEFAULT_EXAMPLE,
                         help="Path to a FASTA file (default: bundled real example)")
    parser.add_argument("--motif", type=str, default=None,
                         help="Optional DNA motif to search for in every record")
    parser.add_argument("--table", type=int, default=11,
                         help="NCBI genetic code table for translation (default: 11, "
                              "bacterial; use 1 for standard/eukaryotic)")
    parser.add_argument("--outdir", type=Path, default=Path(__file__).resolve().parent / "outputs",
                         help="Where to save plots and text output")
    return parser.parse_args()


def main():
    args = parse_args()
    args.outdir.mkdir(exist_ok=True)

    records = read_fasta_records(args.file)
    print(f"Loaded {len(records)} record(s) from {args.file.name}\n")

    gc_values = []
    report_lines = []

    for record in records:
        counts = nucleotide_counts(record.seq)
        gc = gc_content(record.seq)
        at = at_content(record.seq)
        skew = gc_skew(record.seq)
        rna = transcribe(record.seq)
        revcomp = reverse_complement(record.seq)
        protein = translate(record.seq, table=args.table, cds=True)

        gc_values.append(gc)

        print(f"--- {record.id} ({len(record.seq)} bp) ---")
        print(f"  {record.description}")
        print(f"  Nucleotide counts : {counts}")
        print(f"  GC content        : {gc:.1f}%")
        print(f"  AT content        : {at:.1f}%")
        print(f"  GC skew           : {skew:+.3f}")
        print(f"  RNA (first 60 nt) : {rna[:60]}...")
        print(f"  Reverse complement (first 60 nt): {revcomp[:60]}...")
        print(f"  Protein ({len(protein)} aa)     : {protein[:60]}...")

        if args.motif:
            positions = find_motif_positions(record.seq, args.motif)
            if positions:
                print(f"  Motif '{args.motif}' found at position(s): {positions}")
            else:
                print(f"  Motif '{args.motif}' not found.")

        plot_name = f"{record.id}_composition.png"
        visualize.plot_nucleotide_composition(counts, record.id, plot_name)
        print(f"  Pie chart saved   : outputs/{plot_name}")
        print()

        report_lines.append(
            f"{record.id}\t{len(record.seq)}\t{gc:.1f}\t{at:.1f}\t{skew:+.3f}"
        )

    if len(records) > 1:
        visualize.plot_gc_comparison(
            [r.id for r in records], gc_values, "gc_comparison.png"
        )
        print("Comparison bar chart saved: outputs/gc_comparison.png")

    report_path = args.outdir / "summary.tsv"
    with open(report_path, "w") as f:
        f.write("id\tlength_bp\tgc_pct\tat_pct\tgc_skew\n")
        f.write("\n".join(report_lines) + "\n")
    print(f"Summary table saved: {report_path}")


if __name__ == "__main__":
    main()
