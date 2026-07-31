# 🧬 FASTA Sequence Analyzer

## Overview

FASTA Sequence Analyzer is a Python-based bioinformatics application developed to analyze DNA sequences stored in FASTA format. The project performs multiple sequence analyses commonly used in computational biology and molecular biology.

## Features

- Read FASTA files
- Calculate sequence length
- Count A, T, G and C nucleotides
- Calculate GC Content
- Calculate AT Content
- Calculate GC Skew
- DNA to RNA Transcription
- Reverse Complement Generation
- DNA to Protein Translation using Biopython
- DNA Motif Search
- Export analysis results to text files

## Technologies Used

- Python
- Biopython

## Project Structure

```text
FASTA-Sequence-Analyzer/
│
├── main.py
├── sample.fasta
├── requirements.txt
├── README.md
```

## Installation

Install Biopython:

```bash
pip install biopython
```

## Run the Project

```bash
python main.py
```

The program asks for:

- FASTA filename
- DNA motif to search

It then performs the complete sequence analysis and generates output files.

## Future Improvements

- Graphical User Interface (GUI)
- Support for multiple FASTA sequences
- Sequence alignment
- Codon usage analysis
- Restriction enzyme analysis
- Interactive visualization

## Skills Demonstrated

- Python Programming
- Bioinformatics
- File Handling
- Biological Sequence Analysis
- Biopython
- Problem Solving

## Author

**Meghna**

B.Sc. Life Sciences | Aspiring Computational Biologist | Learning AI for Healthcare
## 📸 Example Output

### Terminal Output

![Terminal Output](images/terminal-output.png)
## 📊 Nucleotide Composition

The following pie chart shows the percentage of each nucleotide present in the DNA sequence.

![Pie Chart](images/nucleotide-pie-chart.png)