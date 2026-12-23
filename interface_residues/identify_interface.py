import itertools
import csv
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser, MMCIFParser, is_aa
from scipy.spatial import cKDTree


# ============================================================
# 1. SETTINGS
# ============================================================

STRUCTURE_FILE = "2vgb_fixed_noH.pdb"  # Biological assembly 1
CUTOFF = 5.0                 # Angstroms (4 + 1 Å margin)

# Set to True to include only standard amino acids
# Set to False to include modified amino acids as well
STANDARD_AA_ONLY = False

OUTPUT_DIR = Path("interface_results")
OUTPUT_DIR.mkdir(exist_ok=True)


# ============================================================
# 2. LOAD STRUCTURE
# ============================================================

file_extension = Path(STRUCTURE_FILE).suffix.lower()

if file_extension in [".cif", ".mmcif"]:
    parser = MMCIFParser(QUIET=True)
else:
    parser = PDBParser(QUIET=True)

structure = parser.get_structure("PKLR", STRUCTURE_FILE)

# Use the first model
model = structure[0]

print("Loaded structure:", STRUCTURE_FILE)
print("Chains:", [chain.id for chain in model])


# ============================================================
# 3. EXTRACT PROTEIN ATOMS FROM EACH CHAIN
# ============================================================

chain_data = {}

for chain in model:

    coordinates = []
    residue_labels = []

    for residue in chain:

        if not is_aa(residue, standard=STANDARD_AA_ONLY):
            continue

        for atom in residue:

            # Exclude hydrogen and deuterium atoms
            element = (atom.element or "").strip().upper()

            if element in ["H", "D"]:
                continue

            coordinates.append(atom.coord)

            # Preserve residue name, number and insertion code
            hetflag, resnum, icode = residue.id

            label = (
                f"{residue.resname}{resnum}{icode.strip()}"
            )

            residue_labels.append(label)

    if coordinates:
        chain_data[chain.id] = {
            "coords": np.array(coordinates),
            "residues": residue_labels
        }


# ============================================================
# 4. COMPARE EVERY POSSIBLE CHAIN PAIR
# ============================================================

chain_ids = list(chain_data.keys())

pair_results = []

# Store unique interface residues for each chain
overall_interface = {
    chain_id: set() for chain_id in chain_ids
}

# Store the partner responsible for each interface residue
residue_partners = {
    chain_id: {} for chain_id in chain_ids
}


for chain_a, chain_b in itertools.combinations(chain_ids, 2):

    coords_a = chain_data[chain_a]["coords"]
    coords_b = chain_data[chain_b]["coords"]

    residues_a = chain_data[chain_a]["residues"]
    residues_b = chain_data[chain_b]["residues"]

    # Build spatial trees
    tree_a = cKDTree(coords_a)
    tree_b = cKDTree(coords_b)

    # Calculate minimum atom-to-atom distance
    nearest_distances, _ = tree_a.query(coords_b, k=1)

    min_distance = float(np.min(nearest_distances))

    # Find all atom pairs within the cutoff
    contacts = tree_a.query_ball_tree(tree_b, r=CUTOFF)

    interface_a = set()
    interface_b = set()

    for atom_index_a, contacting_atoms_b in enumerate(contacts):

        if contacting_atoms_b:

            # At least one atom of this residue is in contact
            interface_a.add(residues_a[atom_index_a])

            for atom_index_b in contacting_atoms_b:
                interface_b.add(residues_b[atom_index_b])

    # Remove duplicates
    interface_a = sorted(interface_a)
    interface_b = sorted(interface_b)

    has_interface = bool(interface_a and interface_b)

    print("\n" + "=" * 55)
    print(f"CHAIN {chain_a} - CHAIN {chain_b}")
    print("=" * 55)

    print(f"Minimum distance: {min_distance:.2f} Å")

    if has_interface:

        print(f"Interface residues in chain {chain_a}:")
        print(interface_a)

        print(f"\nInterface residues in chain {chain_b}:")
        print(interface_b)

    else:

        print("NO INTERFACE WITHIN THE SELECTED CUTOFF.")

    # Save pair-specific results
    pair_results.append({
        "Pair": f"{chain_a}-{chain_b}",
        "Minimum distance (A)": round(min_distance, 3),
        "Interface detected": has_interface,
        f"Residues {chain_a}": ";".join(interface_a),
        f"Residues {chain_b}": ";".join(interface_b),
        f"Number in {chain_a}": len(interface_a),
        f"Number in {chain_b}": len(interface_b)
    })

    # Update overall unique interface residue lists
    if has_interface:

        overall_interface[chain_a].update(interface_a)
        overall_interface[chain_b].update(interface_b)

        for residue in interface_a:
            residue_partners[chain_a].setdefault(
                residue, set()
            ).add(chain_b)

        for residue in interface_b:
            residue_partners[chain_b].setdefault(
                residue, set()
            ).add(chain_a)


# ============================================================
# 5. EXPORT PAIRWISE RESULTS
# ============================================================

pair_file = OUTPUT_DIR / "interface_residues_by_pair.csv"

fieldnames = [
    "Pair",
    "Minimum distance (A)",
    "Interface detected",
    "Residues chain 1",
    "Residues chain 2",
    "Number chain 1",
    "Number chain 2"
]

with open(pair_file, "w", newline="") as f:

    writer = csv.DictWriter(f, fieldnames=fieldnames)
    writer.writeheader()

    for row in pair_results:

        chain_a, chain_b = row["Pair"].split("-")

        writer.writerow({
            "Pair": row["Pair"],
            "Minimum distance (A)": row["Minimum distance (A)"],
            "Interface detected": row["Interface detected"],
            "Residues chain 1": row[f"Residues {chain_a}"],
            "Residues chain 2": row[f"Residues {chain_b}"],
            "Number chain 1": row[f"Number in {chain_a}"],
            "Number chain 2": row[f"Number in {chain_b}"]
        })

print("Pairwise results saved to:", pair_file)


# ============================================================
# 6. EXPORT UNIQUE RESIDUES PER CHAIN
# ============================================================

chain_results = []

for chain_id in chain_ids:

    residues = sorted(
        overall_interface[chain_id]
    )

    print("\n" + "=" * 55)
    print(f"ALL INTERFACE RESIDUES IN CHAIN {chain_id}")
    print("=" * 55)

    print(residues)
    print("Total unique residues:", len(residues))

    for residue in residues:

        partners = sorted(
            residue_partners[chain_id][residue]
        )

        chain_results.append({
            "Chain": chain_id,
            "Residue": residue,
            "Interacting partner(s)": ";".join(partners)
        })


chain_file = OUTPUT_DIR / "interface_residues_by_chain.csv"

with open(chain_file, "w", newline="") as f:

    fieldnames = [
        "Chain",
        "Residue",
        "Interacting partner(s)"
    ]

    writer = csv.DictWriter(f, fieldnames=fieldnames)

    writer.writeheader()
    writer.writerows(chain_results)


# ============================================================
# 7. FINAL SUMMARY
# ============================================================

print("\n\n" + "=" * 55)
print("FINAL SUMMARY")
print("=" * 55)

for result in pair_results:

    print(
        f"{result['Pair']}: "
        f"minimum distance = "
        f"{result['Minimum distance (A)']} Å | "
        f"interface = {result['Interface detected']}"
    )

print("\nResults saved in:", OUTPUT_DIR.resolve())

print("\nFiles generated:")
print("- interface_residues_by_pair.csv")
print("- interface_residues_by_chain.csv")
