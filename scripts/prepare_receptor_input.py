
from pathlib import Path
import argparse


def prepare_receptor(
    input_file,
    output_file,
    chain=None,
    remove_residues=None,
    remove_waters=True
):

    input_file = Path(input_file)
    output_file = Path(output_file)

    remove_residues = {
        residue.upper() for residue in (remove_residues or [])
    }

    if not input_file.exists():
        raise FileNotFoundError(
            f"Protein file not found: {input_file}"
        )

    output_file.parent.mkdir(parents=True, exist_ok=True)

    kept_atoms = 0
    removed_atoms = 0
    removed_molecules = set()
    found_chains = set()

    with open(input_file, "r") as source, \
            open(output_file, "w") as destination:

        for line in source:

            if not line.startswith(("ATOM  ", "HETATM")):

                if line.startswith(("END", "TER")):
                    continue

                destination.write(line)
                continue

            record_type = line[:6].strip()
            residue_name = line[17:20].strip()
            chain_id = line[21].strip()

            found_chains.add(chain_id)

            if chain is not None and chain_id != chain:
                removed_atoms += 1
                continue

            if record_type == "HETATM":

                if residue_name in remove_residues:
                    removed_atoms += 1
                    removed_molecules.add(residue_name)
                    continue

                if remove_waters and residue_name == "HOH":
                    removed_atoms += 1
                    removed_molecules.add(residue_name)
                    continue

            destination.write(line)
            kept_atoms += 1

        destination.write("END\n")

    print("\nRECEPTOR CLEANING REPORT")
    print("------------------------")
    print("Input:", input_file.name)
    print("Output:", output_file.name)
    print("Available chains:", sorted(found_chains))
    print("Selected chain:", chain or "All chains")
    print("Atoms retained:", kept_atoms)
    print("Atoms removed:", removed_atoms)
    print("Molecules removed:", sorted(removed_molecules))

    print("\nCleaning completed!")

    return {
        "input": str(input_file),
        "output": str(output_file),
        "atoms_retained": kept_atoms,
        "atoms_removed": removed_atoms,
        "molecules_removed": sorted(removed_molecules)
    }


if __name__ == "__main__":

    parser = argparse.ArgumentParser(
        description="Prepare a protein PDB file for molecular docking."
    )

    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--chain", default=None)
    parser.add_argument(
        "--remove-residues", nargs="*", default=[]
    )
    parser.add_argument(
        "--keep-waters", action="store_true"
    )

    args = parser.parse_args()

    prepare_receptor(
        input_file=args.input,
        output_file=args.output,
        chain=args.chain,
        remove_residues=args.remove_residues,
        remove_waters=not args.keep_waters
    )
