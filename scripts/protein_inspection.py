
from pathlib import Path
from collections import Counter


def inspect_protein(protein_file=None):

    project_folder = Path(__file__).resolve().parent.parent

    if protein_file is None:
        protein_file = (
            project_folder / "data" / "proteins" / "pfDHFR_3QGT.pdb"
        )
    else:
        protein_file = Path(protein_file)

    if not protein_file.exists():
        print("Protein file not found. Check its location and name.")
        return None

    atom_count = 0
    hetero_count = 0

    protein_chains = set()
    protein_residues = set()
    other_molecules = set()
    hetero_by_chain = Counter()

    with open(protein_file, "r") as file:

        for line in file:

            if line.startswith("ATOM  "):

                atom_count += 1

                chain = line[21].strip()
                residue_number = line[22:26]
                insertion_code = line[26]

                protein_chains.add(chain)

                protein_residues.add(
                    (chain, residue_number, insertion_code)
                )

            elif line.startswith("HETATM"):

                hetero_count += 1

                chain = line[21].strip()
                molecule_name = line[17:20].strip()

                other_molecules.add(molecule_name)

                hetero_by_chain[(chain, molecule_name)] += 1

    print("\nPROTEIN INSPECTION REPORT")
    print("----------------------------")

    print("Protein file:", protein_file.name)
    print("Protein atoms:", atom_count)
    print("Protein residues:", len(protein_residues))
    print("Protein chains:", sorted(protein_chains))
    print("Other molecule atoms:", hetero_count)
    print("Other molecules:", sorted(other_molecules))

    print("\nMOLECULES BY PROTEIN CHAIN")

    for (chain, molecule), count in sorted(hetero_by_chain.items()):
        print(f"Chain {chain} - {molecule}: {count} atoms")

    print("\nProtein inspection completed.")

    return {
        "protein_atoms": atom_count,
        "protein_residues": len(protein_residues),
        "protein_chains": sorted(protein_chains),
        "other_molecule_atoms": hetero_count,
        "other_molecules": sorted(other_molecules)
    }


if __name__ == "__main__":
    inspect_protein()
