"""Build downloadable examples and browser reports using the Python assessor."""

import argparse
import json
import shutil
from pathlib import Path

from omicsbench.taxonomy_assessment import assess_abundance


EXAMPLES = Path(__file__).resolve().parents[1] / "examples" / "taxonomy-abundance"
CASES = (
    ("shifted", "Shifted proportions", "prediction.tsv",
     "Species labels match while their proportions swap. At genus rank, one label is replaced."),
    ("matched", "Matching tables", "reference.tsv",
     "The prediction repeats the reference."),
    ("missing", "Missing label", "missing.tsv",
     "One expected label is recovered at each rank. The other is absent."),
    ("unclassified", "All unclassified", "unclassified.tsv",
     "The prediction reports its full weight as unclassified at both ranks."),
)


def write_json(path: Path, payload: object) -> None:
    text = json.dumps(payload, indent=2, allow_nan=False)
    path.write_text(text + "\n", encoding="utf-8", newline="\n")


def build_demo(output: Path) -> None:
    downloads = output / "abundance-examples"
    downloads.mkdir(parents=True, exist_ok=True)
    reference = downloads / "reference.tsv"
    cases = []

    for name in sorted({name for _, _, name, _ in CASES} | {reference.name}):
        shutil.copyfile(EXAMPLES / name, downloads / name)

    for case_id, title, filename, description in CASES:
        prediction = downloads / filename
        report = assess_abundance(reference, prediction)
        report["reference"] = reference.relative_to(output).as_posix()
        report["prediction"] = prediction.relative_to(output).as_posix()
        report_path = downloads / f"{case_id}.json"
        write_json(report_path, report)
        cases.append({
            "id": case_id,
            "title": title,
            "description": description,
            "reference": report["reference"],
            "prediction": report["prediction"],
            "report": report_path.relative_to(output).as_posix(),
            "ranks": report["ranks"],
        })

    write_json(output / "abundance-data.json", cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Built website directory.")
    build_demo(parser.parse_args().output)
