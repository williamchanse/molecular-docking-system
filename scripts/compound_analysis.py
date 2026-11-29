
import csv
import os

from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski


def analyse_compounds():

    project_folder = os.path.dirname(
        os.path.dirname(os.path.abspath(__file__))
    )

    input_file = os.path.join(
        project_folder, "data", "compounds.csv"
    )

    output_file = os.path.join(
        project_folder, "results", "compound_analysis.csv"
    )

    os.makedirs(os.path.dirname(output_file), exist_ok=True)

    print("Starting compound analysis...\n")

    with open(input_file, "r", newline="") as file:

        reader = csv.DictReader(file)

        with open(output_file, "w", newline="") as output:

            writer = csv.writer(output)

            writer.writerow([
                "Compound",
                "Molecular Weight",
                "LogP",
                "H-Bond Donors",
                "H-Bond Acceptors",
                "Rotatable Bonds",
                "TPSA",
                "Lipinski Rule of 5"
            ])

            for row in reader:

                name = row["compound_name"]
                smiles = row["smiles"]

                molecule = Chem.MolFromSmiles(smiles)

                if molecule is not None:

                    mw = round(Descriptors.MolWt(molecule), 2)
                    logp = round(Descriptors.MolLogP(molecule), 2)
                    hbd = Lipinski.NumHDonors(molecule)
                    hba = Lipinski.NumHAcceptors(molecule)
                    rotatable = Lipinski.NumRotatableBonds(molecule)
                    tpsa = round(Descriptors.TPSA(molecule), 2)

                    lipinski = (
                        mw <= 500
                        and logp <= 5
                        and hbd <= 5
                        and hba <= 10
                    )

                    writer.writerow([
                        name, mw, logp, hbd, hba,
                        rotatable, tpsa,
                        "Pass" if lipinski else "Fail"
                    ])

                    print(name, "analysed successfully.")

                else:
                    print(name, "has an invalid SMILES.")

    print("\nCompound analysis completed.")
    print("Results saved to:", output_file)


if __name__ == "__main__":
    analyse_compounds()
