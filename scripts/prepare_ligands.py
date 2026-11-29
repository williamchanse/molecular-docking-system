
import csv
import re
import subprocess
from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parents[1]

MEEKO = PROJECT_DIR / ".venv" / "Scripts" / "mk_prepare_ligand.exe"


def prepare_ligands(input_file=None, output_folder=None):

    from rdkit import Chem
    from rdkit.Chem import AllChem

    input_file = (
        Path(input_file) if input_file
        else PROJECT_DIR / "data" / "compounds.csv"
    )

    output_folder = (
        Path(output_folder) if output_folder
        else PROJECT_DIR / "results" / "ligands"
    )

    pdbqt_folder = PROJECT_DIR / "results" / "ligands_pdbqt"

    if not input_file.is_file():
        raise FileNotFoundError(f"CSV file not found: {input_file}")

    if not MEEKO.is_file():
        raise FileNotFoundError(f"Meeko executable not found: {MEEKO}")

    output_folder.mkdir(parents=True, exist_ok=True)
    pdbqt_folder.mkdir(parents=True, exist_ok=True)

    successful = 0
    failed = 0

    with input_file.open("r", newline="", encoding="utf-8-sig") as file:

        reader = csv.DictReader(file)

        for row in reader:

            name = row["compound_name"].strip()
            smiles = row["smiles"].strip()

            safe_name = re.sub(r"[^A-Za-z0-9_-]+", "_", name)

            print(f"\nPreparing: {name}")

            molecule = Chem.MolFromSmiles(smiles)

            if molecule is None:
                print("Invalid SMILES. Skipping.")
                failed += 1
                continue

            molecule = Chem.AddHs(molecule)

            result = AllChem.EmbedMolecule(molecule, randomSeed=42)

            if result != 0:
                print("3D structure generation failed.")
                failed += 1
                continue

            optimization = AllChem.MMFFOptimizeMolecule(molecule)

            if optimization == -1:
                print("MMFF optimization unavailable.")
                failed += 1
                continue

            molecule.SetProp("_Name", name)

            sdf_file = output_folder / f"{safe_name}.sdf"
            pdbqt_file = pdbqt_folder / f"{safe_name}.pdbqt"

            writer = Chem.SDWriter(str(sdf_file))
            writer.write(molecule)
            writer.close()

            conversion = subprocess.run(
                [
                    str(MEEKO),
                    "-i", str(sdf_file),
                    "-o", str(pdbqt_file)
                ],
                capture_output=True,
                text=True
            )

            if conversion.returncode != 0 or not pdbqt_file.is_file():
                print("Meeko conversion failed.")
                print(conversion.stderr)
                failed += 1
                continue

            print("SDF saved:", sdf_file.name)
            print("PDBQT saved:", pdbqt_file.name)

            successful += 1

    print("\nLIGAND PREPARATION REPORT")
    print("-------------------------")
    print("Successfully prepared:", successful)
    print("Failed:", failed)
    print("SDF folder:", output_folder)
    print("PDBQT folder:", pdbqt_folder)

    return {
        "successful": successful,
        "failed": failed,
        "sdf_folder": str(output_folder),
        "pdbqt_folder": str(pdbqt_folder)
    }


if __name__ == "__main__":
    prepare_ligands()
