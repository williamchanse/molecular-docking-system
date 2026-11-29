from pathlib import Path

project_folder = Path(__file__).resolve().parent.parent
protein_file = project_folder / "results" / "test_receptor.pdbqt"

total_charge = 0.0
atom_count = 0

with open(protein_file, "r") as file:

    for line in file:

        if line.startswith("ATOM") and "NDP" in line:

            charge = float(line[70:76])

            total_charge += charge
            atom_count += 1

print("NDP CHARGE REPORT")
print("-----------------")
print("Number of atoms:", atom_count)
print("Total partial charge:", round(total_charge, 3))