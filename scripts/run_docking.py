
import argparse
import subprocess
from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parents[1]

DEFAULT_VINA = (
    PROJECT_DIR / "tools" / "vina_1.2.7_win (1).exe"
)


def run_docking(
    receptor,
    ligand,
    config,
    out="results/docking/docked_ligand.pdbqt",
    vina=DEFAULT_VINA,
    exhaustiveness=8,
    num_modes=9,
    cpu=0,
    seed=42
):

    receptor = Path(receptor)
    ligand = Path(ligand)
    config = Path(config)
    vina = Path(vina)
    output = Path(out)

    for file in [receptor, ligand, config, vina]:

        if not file.is_file():
            raise FileNotFoundError(f"File not found: {file}")

    output.parent.mkdir(parents=True, exist_ok=True)

    command = [
        str(vina),
        "--receptor", str(receptor),
        "--ligand", str(ligand),
        "--config", str(config),
        "--out", str(output),
        "--exhaustiveness", str(exhaustiveness),
        "--num_modes", str(num_modes),
        "--cpu", str(cpu)
    ]

    if seed is not None:
        command.extend(["--seed", str(seed)])

    print("\nStarting molecular docking...\n")

    result = subprocess.run(
        command,
        capture_output=True,
        text=True
    )

    log_file = output.with_suffix(".log.txt")

    log_file.write_text(
        result.stdout + "\n" + result.stderr,
        encoding="utf-8"
    )

    print(result.stdout)

    if result.returncode != 0:
        raise RuntimeError(
            f"Docking failed. Check the log: {log_file}"
        )

    print("Docking completed successfully!")
    print("Docked poses:", output)
    print("Docking log:", log_file)

    return output


if __name__ == "__main__":

    parser = argparse.ArgumentParser(
        description="General-purpose molecular docking using AutoDock Vina"
    )

    parser.add_argument("--receptor", required=True)
    parser.add_argument("--ligand", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--vina", default=str(DEFAULT_VINA))
    parser.add_argument(
        "--out",
        default="results/docking/docked_ligand.pdbqt"
    )
    parser.add_argument("--exhaustiveness", type=int, default=8)
    parser.add_argument("--num_modes", type=int, default=9)
    parser.add_argument("--cpu", type=int, default=0)
    parser.add_argument("--seed", type=int, default=42)

    args = parser.parse_args()

    run_docking(
        receptor=args.receptor,
        ligand=args.ligand,
        config=args.config,
        out=args.out,
        vina=args.vina,
        exhaustiveness=args.exhaustiveness,
        num_modes=args.num_modes,
        cpu=args.cpu,
        seed=args.seed
    )
