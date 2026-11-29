
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parents[1]

original_file = PROJECT_DIR / "data" / "proteins" / "pfDHFR_3QGT.pdb"
prepared_file = PROJECT_DIR / "results" / "test_receptor.pdbqt"


def extract_ndp_atoms(file_path, pdbqt=False):

    atoms = {}

    with open(file_path, "r") as file:

        for line in file:

            if pdbqt:
                if not line.startswith("ATOM") or "NDP" not in line:
                    continue
            else:
                if not line.startswith("HETATM") or line[17:20].strip() != "NDP":
                    continue

            atom_name = line[12:16].strip()
            chain = line[21].strip()

            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])

            atoms[(chain, atom_name)] = (x, y, z)

    return atoms


original_atoms = extract_ndp_atoms(original_file)
prepared_atoms = extract_ndp_atoms(prepared_file, pdbqt=True)

print("\nNDP ATOM COMPARISON")
print("-------------------")

print("Original NDP atoms:", len(original_atoms))
print("Prepared NDP atoms:", len(prepared_atoms))

common_atoms = set(original_atoms) & set(prepared_atoms)

print("Matching atom names:", len(common_atoms))

if common_atoms:

    differences = []

    for atom in common_atoms:

        original = original_atoms[atom]
        prepared = prepared_atoms[atom]

        difference = sum(
            (a - b) ** 2
            for a, b in zip(original, prepared)
        ) ** 0.5

        differences.append(difference)

    print("Maximum coordinate difference:",
          round(max(differences), 4), "Angstrom")

    print("Mean coordinate difference:",
          round(sum(differences) / len(differences), 4), "Angstrom")
