# molecular-docking-system


## Project Overview

The Molecular Docking System is a Python-based application developed to facilitate molecular docking and the investigation of interactions between small molecules (ligands) and protein targets.

The system integrates cheminformatics tools and AutoDock Vina to perform compound analysis, protein inspection, ligand preparation, receptor preparation, molecular docking and ranking of docking results.

## Project Objectives

- To analyse chemical compounds using their SMILES representations.
- To inspect protein structures and identify potential ligand-binding sites.
- To clean protein receptors for molecular docking.
- To generate and prepare 3D ligand structures.
- To perform single and batch molecular docking.
- To rank compounds based on their predicted binding affinities.

## Technologies Used

- Python
- RDKit
- Meeko
- AutoDock Vina
- Git and GitHub

## Main Features

The system provides the following functions:

1. Compound analysis
2. Protein inspection
3. Ligand inspection and binding-box estimation
4. Protein receptor cleaning
5. Ligand preparation
6. Single-compound docking
7. Batch docking
8. Docking-result ranking

## Project Structure

```text
molecular-docking-system/
│
├── data/
│   ├── compounds.csv
│   └── proteins/
│
├── scripts/
│   ├── compound_analysis.py
│   ├── protein_inspection.py
│   ├── ligand_inspection.py
│   ├── prepare_receptor_input.py
│   ├── prepare_ligands.py
│   ├── run_docking.py
│   ├── run_batch_docking.py
│   └── analyse_docking_results.py
│
├── tools/
├── main.py
├── requirements.txt
├── README.md
└── .gitignore
```

## Installation Requirements

- Python 3.12
- RDKit
- Meeko
- AutoDock Vina
- Visual Studio Code (recommended)

## Installation

1. Clone or download the repository.
2. Open the project directory in Visual Studio Code.
3. Create a virtual environment:

```bash
python -m venv .venv
```

4. Activate the environment on Windows:

```powershell
.\.venv\Scripts\Activate.ps1
```

5. Install the required Python packages:

```bash
pip install -r requirements.txt
```

6. Ensure AutoDock Vina is installed and its executable is available in the tools directory at the path expected by the system.

## Running the System

From the project directory, run:

```bash
python main.py
```

The interactive menu allows users to select the required molecular docking operation.

## Results and Interpretation

The system produces docking output files and reports containing predicted binding affinities.

More negative binding affinity scores indicate more favourable predicted binding according to the AutoDock Vina scoring function.

## Limitations

Docking scores are computational predictions and do not independently establish biological activity or experimental binding.

The reliability of the results depends on appropriate protein preparation, ligand preparation, binding-site selection and docking parameters.

## Conclusion

The project provides an integrated Python-based approach to molecular docking, combining compound analysis, protein and ligand preparation, docking simulations and analysis of predicted binding affinities.

## Author

## Author

**Name:** WILLIAM-CHANSE COFFIE  
**Programme:** Doctor of Pharmacy (PharmD)  
**Department:** Chemistry Department  
**Institution:** University of Ghana 
**Project:** Molecular Docking System

