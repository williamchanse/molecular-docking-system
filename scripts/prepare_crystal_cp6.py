from pathlib import Path
from rdkit import Chem
from rdkit.Chem import AllChem, rdFMCS

project = Path(__file__).resolve().parents[1]

pdb_file = project / "results/crystal_ligand/CP6_chainA.pdb"
output_file = project / "results/crystal_ligand/CP6_crystal.sdf"

smiles = "CCc1nc(N)nc(N)c1c2ccc(Cl)cc2"

template = Chem.MolFromSmiles(smiles)

crystal = Chem.MolFromPDBFile(
    str(pdb_file),
    removeHs=True,
    sanitize=False
)

result = rdFMCS.FindMCS(
    [template, crystal],
    atomCompare=rdFMCS.AtomCompare.CompareElements,
    bondCompare=rdFMCS.BondCompare.CompareAny,
    ringMatchesRingOnly=False,
    completeRingsOnly=False,
    timeout=30
)

if result.numAtoms != 17:
    raise ValueError("Complete CP6 atom matching failed.")

query = Chem.MolFromSmarts(result.smartsString)

template_match = template.GetSubstructMatch(query)
crystal_match = crystal.GetSubstructMatch(query)

if len(template_match) != 17 or len(crystal_match) != 17:
    raise ValueError("Could not map all CP6 atoms.")

coordinates = crystal.GetConformer().GetPositions()

conf = Chem.Conformer(template.GetNumAtoms())

for query_index in range(17):
    template_index = template_match[query_index]
    crystal_index = crystal_match[query_index]

    x, y, z = coordinates[crystal_index]
    conf.SetAtomPosition(template_index, (float(x), float(y), float(z)))

template.RemoveAllConformers()
template.AddConformer(conf)

template = Chem.AddHs(template, addCoords=True)

writer = Chem.SDWriter(str(output_file))
writer.write(template)
writer.close()

print("CRYSTAL CP6 PREPARATION")
print("-----------------------")
print("Heavy atoms:", 17)
print("Hydrogens added:", template.GetNumAtoms() - 17)