
from Bio import SeqIO
from Bio.SeqUtils import gc_fraction
from pathlib import Path

DATA_DIR = Path(__file__).parent / "data"

files = {
    "Woolly Mammoth": "mammoth.fasta",
    "Asian Elephant": "asian_elephant.fasta",
    "African Elephant": "african_elephant.fasta"
}

for species, filename in files.items():
    record = SeqIO.read(DATA_DIR / filename, "fasta")
    sequence = record.seq

    print(f"\nSpecies: {species}")
    print(f"Accession: {record.id}")
    print(f"Sequence Length: {len(sequence)} bp")
    print(f"GC Content: {gc_fraction(sequence)*100:.2f}%")
    print(f"Adenine: {sequence.count('A')}")
    print(f"Thymine: {sequence.count('T')}")
    print(f"Guanine: {sequence.count('G')}")
    print(f"Cytosine: {sequence.count('C')}")

from Bio.Align import PairwiseAligner
from itertools import combinations

aligner = PairwiseAligner()
aligner.mode = "global"
aligner.match_score = 2
aligner.mismatch_score = -1
aligner.open_gap_score = -5
aligner.extend_gap_score = -0.5

sequences = {}

for species, filename in files.items():
    record = SeqIO.read(DATA_DIR / filename, "fasta")
    sequences[species] = record.seq

print("\n--- DNA Sequence Comparison ---")

for sp1, sp2 in combinations(sequences, 2):
    alignment = aligner.align(
        sequences[sp1], sequences[sp2]
    )[0]

    counts = alignment.counts()
    identity = counts.identities / alignment.length * 100

    print(f"\n{sp1} vs {sp2}")
    print(f"Sequence Identity: {identity:.2f}%")
    print(f"Matching Bases: {counts.identities}")
    print(f"Mismatches: {counts.mismatches}")
    print(f"Gap Positions: {counts.gaps}")


import pandas as pd

species_names = list(sequences.keys())

distance_matrix = pd.DataFrame(
    0.0,
    index=species_names,
    columns=species_names
)

for sp1, sp2 in combinations(sequences, 2):
    alignment = aligner.align(
        sequences[sp1], sequences[sp2]
    )[0]

    counts = alignment.counts()
    distance = 1 - counts.identities / alignment.length

    distance_matrix.loc[sp1, sp2] = distance
    distance_matrix.loc[sp2, sp1] = distance

print("\n--- Genetic Distance Matrix ---")
print(distance_matrix.round(4))

RESULTS_DIR = Path(__file__).parent / "results"
RESULTS_DIR.mkdir(exist_ok=True)

distance_matrix.to_csv(
    RESULTS_DIR / "distance_matrix.csv"
)

print("\nDistance matrix saved successfully.")

from Bio import Phylo
from Bio.Phylo.TreeConstruction import (
    DistanceMatrix,
    DistanceTreeConstructor
)
import matplotlib.pyplot as plt

# Convert distances into lower triangular format
matrix = [
    [float(distance_matrix.iloc[i, j])
     for j in range(i + 1)]
    for i in range(len(species_names))
]

dm = DistanceMatrix(species_names, matrix)

# Construct evolutionary tree
constructor = DistanceTreeConstructor()
tree = constructor.upgma(dm)

print("\n--- Evolutionary Tree ---")
Phylo.draw_ascii(tree)

# Save tree in Newick format
Phylo.write(
    tree,
    str(RESULTS_DIR / "evolutionary_tree.nwk"),
    "newick"
)

# Generate tree image
fig, ax = plt.subplots(figsize=(10, 5))

Phylo.draw(tree, axes=ax, do_show=False)

ax.set_title("AncientTrace: Mitochondrial Evolutionary Tree")

fig.savefig(
    RESULTS_DIR / "evolutionary_tree.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

print("\nEvolutionary tree saved successfully.")

# Genetic similarity heatmap

similarity_matrix = (1 - distance_matrix) * 100

fig, ax = plt.subplots(figsize=(8, 6))

heatmap = ax.imshow(
    similarity_matrix,
    cmap="YlGnBu",
    vmin=94,
    vmax=100
)

ax.set_xticks(range(len(species_names)))
ax.set_yticks(range(len(species_names)))

ax.set_xticklabels(
    species_names, rotation=30, ha="right"
)
ax.set_yticklabels(species_names)

for i in range(len(species_names)):
    for j in range(len(species_names)):
        value = similarity_matrix.iloc[i, j]

        ax.text(
            j, i, f"{value:.2f}%",
            ha="center",
            va="center",
            color="white" if value > 97 else "black"
        )

fig.colorbar(heatmap, ax=ax, label="Sequence Identity (%)")

ax.set_title("AncientTrace: Genetic Similarity Heatmap")

fig.tight_layout()

fig.savefig(
    RESULTS_DIR / "similarity_heatmap.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

print("\nSimilarity heatmap saved successfully.")
