"""
visualize.py
--------------
Per-record nucleotide composition pie chart, plus a bar chart comparing
GC content across every record in a multi-FASTA file - useful for
spotting genes whose composition stands out from the rest (which can be
a real signal of horizontal gene transfer, since acquired DNA often
carries a different GC content than its new host's genome).
"""

from pathlib import Path

import matplotlib.pyplot as plt

OUTPUT_DIR = Path(__file__).resolve().parent.parent / "outputs"
OUTPUT_DIR.mkdir(exist_ok=True)


def plot_nucleotide_composition(counts: dict, record_id: str, filename: str) -> None:
    labels = [b for b in "ACGT" if counts.get(b, 0) > 0]
    sizes = [counts[b] for b in labels]

    fig, ax = plt.subplots(figsize=(5, 5))
    ax.pie(sizes, labels=labels, autopct="%1.1f%%", startangle=90,
           colors=["#55A868", "#C44E52", "#4C72B0", "#DD8452"])
    ax.set_title(f"Nucleotide Composition — {record_id}", fontweight="bold")
    ax.axis("equal")
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / filename, dpi=150)
    plt.close(fig)


def plot_gc_comparison(record_ids: list[str], gc_values: list[float], filename: str) -> None:
    order = sorted(range(len(record_ids)), key=lambda i: gc_values[i])
    labels = [record_ids[i] for i in order]
    values = [gc_values[i] for i in order]

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.barh(labels, values, color="#4C72B0")
    ax.set_xlabel("GC content (%)")
    ax.set_title("GC Content Across All Records in the FASTA File", fontweight="bold")
    ax.grid(axis="x", linestyle="--", alpha=0.5)
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / filename, dpi=150)
    plt.close(fig)
