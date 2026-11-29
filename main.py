
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski

from scripts.protein_inspection import inspect_protein
from scripts.ligand_inspection import inspect_ligand
from scripts.prepare_receptor_input import prepare_receptor
from scripts.prepare_ligands import prepare_ligands
from scripts.run_docking import run_docking
from scripts.run_batch_docking import run_batch
from scripts.analyse_docking_results import analyse_results


PROJECT_DIR = Path(__file__).resolve().parent


def analyse_single_compound():

    compound_name = input("Enter compound name: ")
    smiles = input("Enter compound SMILES: ")

    molecule = Chem.MolFromSmiles(smiles)

    if molecule is None:
        print("Invalid SMILES string. Please check your input.")
        return

    print("\nCOMPOUND ANALYSIS")
    print("------------------------")
    print("Compound Name:", compound_name)
    print("Molecular Weight:", round(Descriptors.MolWt(molecule), 2))
    print("LogP:", round(Descriptors.MolLogP(molecule), 2))
    print("Hydrogen Bond Donors:", Lipinski.NumHDonors(molecule))
    print("Hydrogen Bond Acceptors:", Lipinski.NumHAcceptors(molecule))
    print("TPSA:", round(Descriptors.TPSA(molecule), 2))


def show_menu():

    print("\n================================")
    print("     MOLECULAR DOCKING SYSTEM")
    print("================================")
    print("1. Analyse a compound")
    print("2. Inspect a protein")
    print("3. Inspect a ligand and estimate binding box")
    print("4. Clean a protein receptor")
    print("5. Prepare ligands")
    print("6. Perform single-compound docking")
    print("7. Perform batch docking")
    print("8. Rank docking results")
    print("9. Exit")
    print("--------------------------------")


def main():

    while True:

        show_menu()
        choice = input("Select an option (1-9): ").strip()

        try:

            if choice == "1":

                analyse_single_compound()

            elif choice == "2":

                protein = input(
                    "Enter protein PDB path "
                    "(press Enter for default): "
                ).strip()

                if not protein:
                    protein = None

                inspect_protein(protein)

            elif choice == "3":

                protein = input(
                    "Enter protein PDB path "
                    "(press Enter for default): "
                ).strip()

                if not protein:
                    protein = None

                ligand_name = input(
                    "Enter ligand name (default CP6): "
                ).strip()

                if not ligand_name:
                    ligand_name = "CP6"

                inspect_ligand(
                    protein_file=protein,
                    ligand_name=ligand_name
                )

            elif choice == "4":

                input_file = input(
                    "Enter original protein PDB path: "
                ).strip()

                output_file = input(
                    "Enter cleaned protein output path: "
                ).strip()

                chain = input(
                    "Enter chain ID (press Enter for all chains): "
                ).strip()

                residues = input(
                    "Enter residue names to remove, separated by commas: "
                ).strip()

                remove_residues = [
                    item.strip()
                    for item in residues.split(",")
                    if item.strip()
                ]

                prepare_receptor(
                    input_file=input_file,
                    output_file=output_file,
                    chain=chain if chain else None,
                    remove_residues=remove_residues
                )

            elif choice == "5":

                prepare_ligands()

            elif choice == "6":

                receptor = input(
                    "Enter prepared receptor PDBQT path: "
                ).strip()

                ligand = input(
                    "Enter ligand PDBQT path: "
                ).strip()

                config = input(
                    "Enter docking box configuration path: "
                ).strip()

                output = input(
                    "Enter output path "
                    "(press Enter for default): "
                ).strip()

                if not output:
                    output = (
                        "results/docking/docked_ligand.pdbqt"
                    )

                run_docking(
                    receptor=receptor,
                    ligand=ligand,
                    config=config,
                    out=output
                )

            elif choice == "7":

                receptor = input(
                    "Enter prepared receptor PDBQT path: "
                ).strip()

                config = input(
                    "Enter docking box configuration path: "
                ).strip()

                run_batch(
                    receptor=receptor,
                    config=config
                )

            elif choice == "8":

                analyse_results()

            elif choice == "9":

                print("\nThank you for using the Molecular Docking System.")
                break

            else:

                print("Invalid selection. Please choose 1-9.")

        except Exception as error:

            print("\nAn error occurred:")
            print(error)


if __name__ == "__main__":
    main()
