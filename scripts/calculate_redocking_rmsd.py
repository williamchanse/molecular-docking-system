from pathlib import Path
import numpy as np
from rdkit import Chem

project = Path(__file__).resolve().parents[1]

crystal_file = project / "results/crystal_ligand/CP6_crystal.sdf"
prepared_file = project / "results/crystal_ligand/CP6_crystal.pdbqt"
docked_file = project / "results/docking/CP6_redocked.pdbqt"

crystal = Chem.SDMolSupplier(
    str(crystal_file), removeHs=False
)[0]

if crystal is None:
    raise ValueError("Crystal structure could not be loaded.")


with open(prepared_file) as file:
    prepared_lines = file.readlines()

smiles = None
smiles_to_prepared = {}

for line in prepared_lines:
    if line.startswith("REMARK SMILES IDX "):
        values = line.split()[3:]

        for i in range(0, len(values), 2):
            smiles_index = int(values[i]) - 1
            prepared_serial = int(values[i + 1])
            smiles_to_prepared[smiles_index] = prepared_serial

    elif line.startswith("REMARK SMILES "):
        if not line.startswith("REMARK SMILES IDX "):
            smiles = line.replace("REMARK SMILES ", "").strip()

template = Chem.MolFromSmiles(smiles)


prepared_heavy = [
    int(line[6:11])
    for line in prepared_lines
    if line.startswith("ATOM")
    and line[76:78].strip() not in ("H", "D")
]


prepared_to_docked = {
    serial: index + 1
    for index, serial in enumerate(prepared_heavy)
}


with open(docked_file) as file:
    lines = file.readlines()

docked_coordinates = {}
active = False

for line in lines:
    if line.startswith("MODEL"):
        active = True
        continue

    if line.startswith("ENDMDL"):
        break

    if active and line.startswith("ATOM"):
        serial = int(line[6:11])
        element = line[76:78].strip()

        if element not in ("H", "D"):
            docked_coordinates[serial] = np.array([
                float(line[30:38]),
                float(line[38:46]),
                float(line[46:54])
            ])

print("\nMAPPING DIAGNOSTICS")
print("SMILES atom count:", template.GetNumAtoms())
print("SMILES-to-prepared mapping:", smiles_to_prepared)
print("Prepared heavy atom serials:", prepared_heavy)
print("Prepared-to-docked mapping:", prepared_to_docked)
print("Docked heavy atom serials:", sorted(docked_coordinates))
matches = crystal.GetSubstructMatches(
    template,
    uniquify=False,
    useChirality=False
)

if not matches:
    raise ValueError("No valid chemical atom mapping found.")

rmsd_values = []

for match in matches:
    crystal_coords = []
    predicted_coords = []

    for smiles_index in range(template.GetNumAtoms()):
        crystal_index = match[smiles_index]

        prepared_serial = smiles_to_prepared[smiles_index]
        docked_serial = prepared_serial
        crystal_position = crystal.GetConformer().GetAtomPosition(
            crystal_index
        )

        crystal_coords.append([
            crystal_position.x,
            crystal_position.y,
            crystal_position.z
        ])

        predicted_coords.append(docked_coordinates[docked_serial])

    crystal_coords = np.array(crystal_coords)
    predicted_coords = np.array(predicted_coords)

    rmsd = np.sqrt(np.mean(np.sum(
        (crystal_coords - predicted_coords) ** 2,
        axis=1
    )))

    rmsd_values.append(rmsd)

best_rmsd = min(rmsd_values)

print("\nCP6 REDOCKING VALIDATION")
print("------------------------")
print("Heavy atoms compared:", template.GetNumAtoms())
print("Mappings examined:", len(rmsd_values))
print(f"Best RMSD: {best_rmsd:.3f} Å")

if best_rmsd <= 2.0:
    print("Interpretation: Successful pose reproduction.")
else:
    print("Interpretation: Pose differs from the crystal structure.")