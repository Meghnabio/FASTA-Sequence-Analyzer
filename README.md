# FASTA Sequence Analyzer v2

A general-purpose command-line tool for analysing FASTA files: nucleotide
composition, GC/AT content, GC skew, transcription, reverse complement,
translation, and motif search — rebuilt to actually handle real FASTA
files correctly, with tests, and demonstrated on a real dataset.

## What changed from v1

The original version read a FASTA file with `lines[1].strip()` — literally
just the second line of the file. Real sequences wrap across many lines and
a file can hold multiple records, so that approach would silently truncate
or mis-read almost any real-world FASTA file. This version:

- Reads FASTA files properly with `Bio.SeqIO.parse()` — correct for any
  number of lines per sequence and any number of records.
- Is organised into small, tested functions (`src/`) instead of one long
  script, so each piece can be verified independently.
- Uses `Bio.Seq`'s own `reverse_complement()` and `translate()` instead of
  a hand-written base-complement dictionary, which used to crash with a
  `KeyError` on any real sequence containing an ambiguity code like `N`.
- Creates its output folder automatically (`outputs/`) instead of
  crashing on a clean checkout with `FileNotFoundError`.
- Runs non-interactively via command-line arguments, so it can be
  scripted or tested, while still defaulting sensibly with zero arguments.
- Has 23 passing unit tests (`tests/`) covering every module.

## The real dataset

By default (no `--file` given), the tool analyses **10 real genes** from
NCBI accession **NC_005816.1** — the *Yersinia pestis* (plague bacterium)
plasmid pPCP1 — the same genome used in my
[DNA-Analyzer-v2](../DNA-Analyzer-v2) project, this time treated as a
genuine multi-record FASTA batch (`data/pPCP1_genes.fasta`) rather than
one gene at a time. Every sequence is real, taken directly from the
NCBI-curated GenBank record (`data/NC_005816.gb`).

## A real finding: do these genes have a ribosome binding site?

Bacteria find where to start translating largely via a short purine-rich
sequence just upstream of the start codon — the **Shine-Dalgarno
sequence**, classically summarised as `AGGAGG` (real instances are often
shorter and more variable). `scripts/shine_dalgarno_demo.py` extracts the
20 bp immediately upstream of each of the 10 real genes' start codons
(correctly reverse-complemented for reverse-strand genes) and checks for
this signal:

```
Gene       Strand  20 bp upstream of start codon     Shine-Dalgarno-like?
------------------------------------------------------------------------------------------
—              +1  CTCCTGATTCAGGAGAGTTT              AGGAG, GGAG
—              +1  TCATTCTGCAGAGGAGTGGC              AGGAG, GGAG
rop            +1  TGACGGAGCACAACGGAATA              GGAG
—              +1  GATAACGCCGGAAAGAACAT              no match
pim            +1  TTTATTTATGTAAGAACAGG              no match
pst            -1  TGTGTTAAAGAGGAATTTTT              no match
—              +1  TTATTTTCTCTGTCAATAAT              no match
pla            +1  AGAGAGATTAAGGGTGTCTA              no match
—              -1  AACACACTGGAGAGCAAGTA              GGAG
—              -1  ACGCTCTTCAGGAAAAGGTT              no match
```

**4 of 10 genes** show a recognisable Shine-Dalgarno-like sequence within
20 bp of their start codon. This is a real, honest result, not a clean
10/10 — the Shine-Dalgarno sequence is genuinely degenerate in real
bacteria (spacing and exact sequence vary gene to gene), so roughly half
showing a clear match is consistent with the known variability of real
ribosome binding sites, not a bug in the search.

As a smaller bonus finding: `main.py --motif GAATTC` (searching for the
EcoRI restriction site) finds a real match at position 460 of the
`orf4` transposase gene — a genuine restriction site, useful to know if
this DNA were ever being cloned with EcoRI.

## Visualisations

![GC content across all 10 real genes](outputs/gc_comparison.png)

*GC content compared across every gene in the batch — `pim` and `pst` stand
out as noticeably more AT-rich than the rest.*

![Nucleotide composition of pla](outputs/pla_composition.png)

*Composition of `pla`, the virulence gene — full breakdown for every gene
is generated in `outputs/` when you run `main.py`.*

## Skills Demonstrated

- Python programming (modular, tested code — not a single script)
- Biopython (SeqIO, Seq, genetic code tables, GenBank parsing)
- Unit testing (pytest, known-answer test design)
- Command-line tool design (argparse)
- Real biological dataset handling (NCBI/GenBank data, multi-record FASTA)
- Data visualisation (matplotlib)
- Debugging and validating a real, subtle bug (genetic code table selection)

## Project structure

```
FASTA-Sequence-Analyzer/
├── data/
│   ├── pPCP1_genes.fasta         # real multi-record FASTA, 10 genes
│   └── NC_005816.gb              # real annotated genome (for the SD demo)
├── src/
│   ├── fasta_io.py                # robust multi-line/multi-record reading
│   ├── sequence_stats.py          # nucleotide counts, GC/AT%, GC skew
│   ├── transformations.py         # transcribe, reverse complement, translate
│   ├── motif_search.py            # generic motif search + Shine-Dalgarno
│   └── visualize.py               # composition pie chart + GC comparison
├── scripts/
│   └── shine_dalgarno_demo.py     # the real-biology worked example above
├── tests/
│   ├── test_sequence_stats.py     # 9 tests
│   ├── test_transformations.py    # 6 tests
│   └── test_motif_search.py       # 8 tests
├── outputs/                       # generated plots + summary.tsv
├── main.py
├── requirements.txt
├── LICENSE
└── README.md
```

## Running it

```bash
pip install -r requirements.txt

# analyse the bundled real example (all 10 genes)
python main.py

# search every record for a motif
python main.py --motif GAATTC

# analyse your own FASTA file, with the standard/eukaryotic genetic code
python main.py --file your_sequences.fasta --table 1

# the Shine-Dalgarno worked example
python scripts/shine_dalgarno_demo.py
```

## Running the tests

```bash
python -m pytest tests/
```

23 tests, covering known-answer cases for every module (e.g. "GC content
of an all-GC sequence is 100%", "reverse complement of a sequence with an
ambiguous base doesn't crash", "a GTG start codon under the bacterial
genetic code table translates to Met, not Val").

## Possible extensions

- Support gzipped FASTA files.
- Add codon usage bias analysis per gene.
- Extend the Shine-Dalgarno search to report the exact spacing to the
  start codon, not just presence/absence.

## Author

**Meghna** — B.Sc. Life Sciences | Aspiring Computational Biologist |
Learning AI for Healthcare

## Citation

Zhou, D. et al. (2004). *Genetics of metabolic variations between
Yersinia pestis biovars and the proposal of a new biovar, microtus.*
J. Bacteriol. 186(15), 5147-5152. NCBI Reference Sequence: NC_005816.1.
