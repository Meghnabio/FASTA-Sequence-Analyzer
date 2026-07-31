from Bio.Seq import Seq
import matplotlib.pyplot as plt

try:
    filename = input("Enter the FASTA file name: ")
    
    file = open(filename, "r")
except FileNotFoundError:
    print("File not found!")
    exit()

# Read all lines
lines = file.readlines()

# Header
header = lines[0].strip()

# DNA Sequence
sequence = lines[1].strip()

print("Sequence Name:", header)
print("DNA Sequence:", sequence)
print("Length:", len(sequence))

file.close()
# count each nucleotide

A = sequence.count("A")
T = sequence.count("T")
G = sequence.count("G")
C = sequence.count("C")

print("Nucleotide Counts:")
print("A:", A)
print("T:", T)
print("G:", G)
print("C:", C)
GC_content = (G + C) / len(sequence) * 100
print("GC Content: {:.2f}%".format(GC_content))
# Save results to a text file

output = open("results/output.txt", "w")

output.write(f"Sequence Name: {header}\n")
output.write(f"DNA Sequence: {sequence}\n")
output.write(f"Sequence Length: {len(sequence)}\n\n")

output.write("Nucleotide Count\n")
output.write("-----------------\n")
output.write(f"A: {A}\n")
output.write(f"T: {T}\n")
output.write(f"G: {G}\n")
output.write(f"C: {C}\n\n")

output.write(f"GC Content: {GC_content:.2f}%")
AT_content = (A + T) / len(sequence) * 100
gc_skew = (G - C) / (G + C) if (G + C) != 0 else 0

print("AT Content: {:.2f}%".format(AT_content))
print("GC Skew: {:.2f}".format(gc_skew))

output.write(f"AT Content: {AT_content:.2f}%\n")
output.write(f"GC Skew: {gc_skew:.2f}\n")

print("\nResults saved to output.txt")
output.close()
# DNA to RNA transcription
rna_sequence = sequence.replace("T", "U")
print("RNA Sequence:", rna_sequence)
output_rna = open("results/rna_output.txt", "w")
output_rna.write(f"RNA Sequence: {rna_sequence}\n")
output_rna.close()
print("RNA sequence saved to rna_output.txt")
# Reverse Complement

complement = {
    "A": "T",
    "T": "A",
    "G": "C",
    "C": "G"
}

reverse_complement = ""

for base in sequence:
    reverse_complement += complement[base]

reverse_complement = reverse_complement[::-1]

print("\nReverse Complement:")
print(reverse_complement)
output_reverse = open("results/reverse_complement.txt", "w")

output_reverse.write(reverse_complement)

output_reverse.close()

print("Reverse Complement saved to reverse_complement.txt")
# DNA to Protein Translation
dna_seq = Seq(sequence)
protein_seq = dna_seq.translate()
print("\nProtein Sequence:")
print(protein_seq)
protein_output = open("results/protein_output.txt", "w")
protein_output.write(f"Protein Sequence: {protein_seq}\n")
protein_output.close()
print("Protein sequence saved to protein_output.txt")
# Motif Search
motif = input("\nEnter motif to search (e.g. ATG): ").upper()

positions = []

for i in range(len(sequence) - len(motif) + 1):
    if sequence[i:i+len(motif)] == motif:
        positions.append(i + 1)   # +1 for biological numbering

if positions:
    print(f"Motif '{motif}' found at positions: {positions}")

    motif_file = open("results/motif_output.txt", "w")
    motif_file.write(f"Motif: {motif}\n")
    motif_file.write(f"Positions: {positions}\n")
    motif_file.close()

    print("Motif results saved to motif_output.txt")

else:
    print(f"Motif '{motif}' not found.")
    # ==========================
# NUCLEOTIDE PIE CHART
# ==========================

labels = ["A", "T", "G", "C"]
sizes = [A, T, G, C]

plt.figure(figsize=(6, 6))
plt.pie(
    sizes,
    labels=labels,
    autopct="%1.1f%%",
    startangle=90
)

plt.title("Nucleotide Composition")
plt.axis("equal")

plt.savefig("images/nucleotide-pie-chart.png")

plt.show()

print("Pie chart saved to images/nucleotide-pie-chart.png")