
from pathlib import Path
from collections import defaultdict


def inspect_ligand(protein_file=None, ligand_name="CP6", padding=10):

    project_folder = Path(__file__).resolve().parent.parent

    if protein_file is None:
        protein_file = (
            project_folder / "data" / "proteins" / "pfDHFR_3QGT.pdb"
        )
    else:
        protein_file = Path(protein_file)

    if not protein_file.exists():
        print("Protein file not found.")
        return None

    ligand_coordinates = defaultdict(list)
    hetero_residues = set()

    with open(protein_file, "r") as file:

        for line in file:

            if line.startswith(("ATOM  ", "HETATM")):

                molecule_name = line[17:20].strip()
                chain = line[21].strip()

                if line.startswith("HETATM"):

                    residue_number = line[22:26].strip()
                    hetero_residues.add(
                        (molecule_name, chain, residue_number)
                    )

                if molecule_name == ligand_name:

                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])

                    ligand_coordinates[chain].append((x, y, z))

    if not ligand_coordinates:
        print(f"Ligand {ligand_name} was not found.")
        return None

    results = {}

    for chain, coordinates in ligand_coordinates.items():

        x_values = [atom[0] for atom in coordinates]
        y_values = [atom[1] for atom in coordinates]
        z_values = [atom[2] for atom in coordinates]

        center_x = sum(x_values) / len(x_values)
        center_y = sum(y_values) / len(y_values)
        center_z = sum(z_values) / len(z_values)

        box_x = max(x_values) - min(x_values) + padding
        box_y = max(y_values) - min(y_values) + padding
        box_z = max(z_values) - min(z_values) + padding

        results[chain] = {
            "center": (
                round(center_x, 3),
                round(center_y, 3),
                round(center_z, 3)
            ),
            "box": (
                round(box_x, 3),
                round(box_y, 3),
                round(box_z, 3)
            ),
            "atoms": len(coordinates)
        }

        print("\nCHAIN:", chain)
        print("Ligand:", ligand_name)
        print("Ligand atoms:", len(coordinates))

        print("Docking centre:", results[chain]["center"])
        print("Suggested box dimensions:", results[chain]["box"])

        print("\nLIGAND RESIDUE DETAILS")

        for residue in sorted(hetero_residues):
            if residue[0] == ligand_name:
               print(residue)

    return results


if __name__ == "__main__":
    inspect_ligand()
