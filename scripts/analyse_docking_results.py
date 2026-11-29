
import csv
from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parents[1]


def analyse_results(
    input_file=None,
    output_file=None
):

    if input_file is None:
        input_file = (
            PROJECT_DIR / "results" / "docking" /
            "batch" / "batch_docking_results.csv"
        )
    else:
        input_file = Path(input_file)

    if output_file is None:
        output_file = (
            PROJECT_DIR / "results" / "docking" /
            "batch" / "ranked_docking_results.csv"
        )
    else:
        output_file = Path(output_file)

    if not input_file.exists():
        raise FileNotFoundError(
            f"Results file not found: {input_file}"
        )

    compounds = []

    with input_file.open(
        "r", newline="", encoding="utf-8"
    ) as file:

        reader = csv.DictReader(file)

        for row in reader:

            if row["status"] != "Successful":
                continue

            try:
                score = float(
                    row["best_affinity_kcal_mol"]
                )
            except (ValueError, TypeError):
                continue

            compounds.append({
                "compound_name": row["compound_name"],
                "best_affinity_kcal_mol": score
            })

    compounds.sort(
        key=lambda compound:
        compound["best_affinity_kcal_mol"]
    )

    print("\nDOCKING RESULT RANKING")
    print("---------------------")

    for rank, compound in enumerate(
        compounds, start=1
    ):
        print(
            f"{rank}. {compound['compound_name']}: "
            f"{compound['best_affinity_kcal_mol']} kcal/mol"
        )

    output_file.parent.mkdir(
        parents=True, exist_ok=True
    )

    with output_file.open(
        "w", newline="", encoding="utf-8"
    ) as file:

        writer = csv.DictWriter(
            file,
            fieldnames=[
                "compound_name",
                "best_affinity_kcal_mol"
            ]
        )

        writer.writeheader()
        writer.writerows(compounds)

    print("\nRanked results saved to:")
    print(output_file)

    return compounds


if __name__ == "__main__":
    analyse_results()
