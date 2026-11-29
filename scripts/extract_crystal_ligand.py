from pathlib import Path
PROJECT_DIR = Path(__file__).resolve().parents[1]
INPUT_FILE = (PROJECT_DIR / "data" / "proteins" / "pfDHFR_3QGT.pdb")
OUTPUT_FOLDER = PROJECT_DIR / "results" / "crystal_ligand"
OUTPUT_FILE = OUTPUT_FOLDER / "CP6_chainA.pdb"
def extract_ligand():
    OUTPUT_FOLDER.mkdir(parents=True, exist_ok=True)
    ligand_atoms = []
    with INPUT_FILE.open("r") as pdb_file:
        for line in pdb_file:
            if line.startswith(("ATOM  ", "HETATM")):
                residue_name = line[17:20].strip()
                chain = line[21].strip()
                residue_number = line[22:26].strip()
                if (residue_name == "CP6"and chain == "A"and residue_number == "609"):
                    ligand_atoms.append(line)
    if not ligand_atoms:
        raise ValueError("CP6 was not found in the PDB file.")
    with OUTPUT_FILE.open("w") as output:
        output.writelines(ligand_atoms)
        output.write("END\n")
    print("CRYSTAL LIGAND EXTRACTION")
    print("------------------------")
    print(f"Ligand: CP6")
    print(f"Chain: A")
    print(f"Residue: 609")
    print(f"Atoms extracted: {len(ligand_atoms)}")
    print(f"Saved to: {OUTPUT_FILE}")
if __name__ == "__main__":
    extract_ligand()
