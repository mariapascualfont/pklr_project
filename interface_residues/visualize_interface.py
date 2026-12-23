
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


# ============================================================
# SETTINGS
# ============================================================

INPUT_DIR = Path("interface_results")
OUTPUT_DIR = Path("interface_visualizations")
OUTPUT_DIR.mkdir(exist_ok=True)


# ============================================================
# LOAD CSV FILES
# ============================================================

pair_file = INPUT_DIR / "interface_residues_by_pair.csv"
chain_file = INPUT_DIR / "interface_residues_by_chain.csv"

with open(pair_file, newline="") as f:
    pair_data = list(csv.DictReader(f))

with open(chain_file, newline="") as f:
    chain_data = list(csv.DictReader(f))


# ============================================================
# 1. BAR CHART: RESIDUE COUNTS PER CHAIN PAIR
# ============================================================

pairs = [row["Pair"] for row in pair_data]

counts_1 = [
    int(row["Number chain 1"]) for row in pair_data
]

counts_2 = [
    int(row["Number chain 2"]) for row in pair_data
]

x = np.arange(len(pairs))
width = 0.35

fig, ax = plt.subplots(figsize=(10, 6))

ax.bar(x - width / 2, counts_1, width, label="Chain 1")
ax.bar(x + width / 2, counts_2, width, label="Chain 2")

ax.set_xlabel("Chain pair")
ax.set_ylabel("Number of interface residues")
ax.set_title("Interface residue counts at 5 Å cutoff")
ax.set_xticks(x)
ax.set_xticklabels(pairs)
ax.legend()
ax.grid(axis="y", alpha=0.3)

plt.tight_layout()
plt.savefig(OUTPUT_DIR / "interface_residue_counts.png", dpi=300)
plt.close()


# ============================================================
# 2. SEQUENCE MAP: SELECTED RESIDUES PER CHAIN
# ============================================================

chains = sorted(set(row["Chain"] for row in chain_data))

fig, ax = plt.subplots(figsize=(12, 5))

for y, chain in enumerate(chains):

    positions = []

    for row in chain_data:
        if row["Chain"] == chain:

            # Extract the numeric residue position.
            # Labels such as ASP67 or GLU416 are supported.
            label = row["Residue"]
            number = ""

            for character in label:
                if character.isdigit() or (
                    character == "-" and number == ""
                ):
                    number += character
                else:
                    if number:
                        break

            if number:
                positions.append(int(number))

    positions = sorted(set(positions))

    ax.scatter(
        positions,
        [y] * len(positions),
        label=f"Chain {chain}",
        s=25
    )

ax.set_yticks(range(len(chains)))
ax.set_yticklabels([f"Chain {c}" for c in chains])
ax.set_xlabel("Residue number")
ax.set_title("Distribution of interface residues along each chain")
ax.grid(axis="x", alpha=0.3)

plt.tight_layout()
plt.savefig(OUTPUT_DIR / "interface_sequence_map.png", dpi=300)
plt.close()


# ============================================================
# 3. CONTACT MATRIX: NUMBER OF RESIDUES PER CHAIN PAIR
# ============================================================

matrix = np.zeros((len(chains), len(chains)))

for row in pair_data:

    chain_a, chain_b = row["Pair"].split("-")

    i = chains.index(chain_a)
    j = chains.index(chain_b)

    # Use the mean of the residue counts on both sides
    # as a simple summary of the interface size.
    count_a = int(row["Number chain 1"])
    count_b = int(row["Number chain 2"])

    matrix[i, j] = (count_a + count_b) / 2
    matrix[j, i] = matrix[i, j]

fig, ax = plt.subplots(figsize=(7, 6))

image = ax.imshow(matrix, cmap="viridis")

ax.set_xticks(range(len(chains)))
ax.set_yticks(range(len(chains)))
ax.set_xticklabels(chains)
ax.set_yticklabels(chains)

ax.set_xlabel("Chain")
ax.set_ylabel("Chain")
ax.set_title("Interface size between chain pairs")

for i in range(len(chains)):
    for j in range(len(chains)):
        if i != j:
            ax.text(
                j, i,
                f"{matrix[i, j]:.0f}",
                ha="center",
                va="center",
                color="white"
            )

fig.colorbar(image, ax=ax, label="Mean number of interface residues")

plt.tight_layout()
plt.savefig(OUTPUT_DIR / "interface_contact_matrix.png", dpi=300)
plt.close()


print("Visualizations saved in:", OUTPUT_DIR.resolve())
print("Generated:")
print("- interface_residue_counts.png")
print("- interface_sequence_map.png")
print("- interface_contact_matrix.png")
