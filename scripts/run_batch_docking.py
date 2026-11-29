
import argparse
import csv
import re
import subprocess
from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parents[1]

DEFAULT_VINA = (
    PROJECT_DIR / "tools" / "vina_1.2.7_win (1).exe"
)


def run_batch(
    receptor,
    config,
    csv_file=None,
    ligand_folder=None,
    vina=DEFAULT_VINA,
    output_folder=None,
    exhaustiveness=8,
    num_modes=9,
    cpu=0,
    seed=42
):

    csv_file = Path(csv_file) if csv_file else PROJECT_DIR / "data" / "compounds.csv"

    ligand_folder = (
        Path(ligand_folder) if ligand_folder
        else PROJECT_DIR / "results" / "ligands_pdbqt"
    )

    receptor = Path(receptor)
    config = Path(config)
    vina = Path(vina)

    output_folder = (
        Path(output_folder) if output_folder
        else PROJECT_DIR / "results" / "docking" / "batch"
    )

    for path in [csv_file, receptor, config, vina]:

        if not path.is_file():
            raise FileNotFoundError(f"Not found: {path}")

    if not ligand_folder.is_dir():
        raise FileNotFoundError(
            f"Ligand folder not found: {ligand_folder}"
        )

    output_folder.mkdir(parents=True, exist_ok=True)

    results = []

    with csv_file.open(
        "r", newline="", encoding="utf-8-sig"
    ) as file:

        reader = csv.DictReader(file)

        if (
            not reader.fieldnames
            or "compound_name" not in reader.fieldnames
        ):
            raise ValueError(
                "CSV must contain 'compound_name'"
            )

        for row in reader:

            name = (row.get("compound_name") or "").strip()

            if not name:
                print("Skipping row: compound name is empty")
                continue

            safe_name = re.sub(
                r"[^A-Za-z0-9_-]+", "_", name
            )

            ligand = ligand_folder / f"{safe_name}.pdbqt"

            print(f"\nDocking: {name}")

            if not ligand.is_file():

                print(f"Skipping {name}: ligand file missing")

                results.append({
                    "compound_name": name,
                    "best_affinity_kcal_mol": "",
                    "status": "Missing ligand file"
                })

                continue

            docked_file = (
                output_folder / f"{safe_name}_docked.pdbqt"
            )

            command = [
                str(vina),
                "--receptor", str(receptor),
                "--ligand", str(ligand),
                "--config", str(config),
                "--out", str(docked_file),
                "--exhaustiveness", str(exhaustiveness),
                "--num_modes", str(num_modes),
                "--cpu", str(cpu)
            ]

            if seed is not None:
                command.extend(["--seed", str(seed)])

            process = subprocess.run(
                command,
                capture_output=True,
                text=True
            )

            log_file = (
                output_folder / f"{safe_name}_docking.log.txt"
            )

            log_file.write_text(
                process.stdout + "\n" + process.stderr,
                encoding="utf-8"
            )

            if process.returncode != 0:

                print(f"Docking failed for {name}")

                results.append({
                    "compound_name": name,
                    "best_affinity_kcal_mol": "",
                    "status": "Docking failed"
                })

                continue

            affinity = ""

            for line in process.stdout.splitlines():

                parts = line.split()

                if len(parts) >= 2 and parts[0] == "1":

                    try:
                        affinity = float(parts[1])
                        break
                    except ValueError:
                        pass

            if affinity == "":
                status = "Completed; affinity not extracted"
            else:
                status = "Successful"

            results.append({
                "compound_name": name,
                "best_affinity_kcal_mol": affinity,
                "status": status
            })

            print(f"Best affinity: {affinity} kcal/mol")

    results.sort(
        key=lambda item: (
            item["best_affinity_kcal_mol"] == "",
            item["best_affinity_kcal_mol"]
            if item["best_affinity_kcal_mol"] != ""
            else 0
        )
    )

    report = output_folder / "batch_docking_results.csv"

    with report.open(
        "w", newline="", encoding="utf-8"
    ) as file:

        writer = csv.DictWriter(
            file,
            fieldnames=[
                "compound_name",
                "best_affinity_kcal_mol",
                "status"
            ]
        )

        writer.writeheader()
        writer.writerows(results)

    print("\nBATCH DOCKING COMPLETED")
    print("Results saved to:", report)

    return results


if __name__ == "__main__":

    parser = argparse.ArgumentParser(
        description="Batch molecular docking using AutoDock Vina"
    )

    parser.add_argument("--csv", default="data/compounds.csv")
    parser.add_argument(
        "--ligand_folder",
        default="results/ligands_pdbqt"
    )
    parser.add_argument("--receptor", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--vina", default=str(DEFAULT_VINA))
    parser.add_argument(
        "--output",
        default="results/docking/batch"
    )
    parser.add_argument("--exhaustiveness", type=int, default=8)
    parser.add_argument("--num_modes", type=int, default=9)
    parser.add_argument("--cpu", type=int, default=0)
    parser.add_argument("--seed", type=int, default=42)

    args = parser.parse_args()

    run_batch(
        receptor=args.receptor,
        config=args.config,
        csv_file=args.csv,
        ligand_folder=args.ligand_folder,
        vina=args.vina,
        output_folder=args.output,
        exhaustiveness=args.exhaustiveness,
        num_modes=args.num_modes,
        cpu=args.cpu,
        seed=args.seed
    )
