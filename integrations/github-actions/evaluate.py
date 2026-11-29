"""Run the installed OpenOmicsBench result gate and save its evidence."""

import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from omicsbench import Collection


BENCHMARK = "singlecell-001"
POLICY = Path(__file__).with_name("policy.json")


def write_example(results: Path, example: str) -> None:
    reference = Collection().get(BENCHMARK).file(role="cell_metadata", tier="expected")
    prediction = results / f"{BENCHMARK}.cells.tsv"
    with reference.open(encoding="utf-8", newline="") as source, prediction.open(
        "w", encoding="utf-8", newline="",
    ) as target:
        rows = csv.DictReader(source, delimiter="\t")
        writer = csv.writer(target, delimiter="\t", lineterminator="\n")
        writer.writerow(["cell_id", "label"])
        for row in rows:
            label = row["label"] if example == "reference" else "one-cluster"
            writer.writerow([row["cell_id"], label])
    method = {"schema_version": "1.0", "name": f"Synthetic {example} labels", "version": "1"}
    (results / "method.json").write_text(json.dumps(method) + "\n", encoding="utf-8")


def run_suite(command: str, arguments: list[str], report: Path, junit: Path) -> int:
    done = subprocess.run(
        [sys.executable, "-m", "omicsbench", "suite", command, *arguments,
         "--json", str(report), "--junit", str(junit)],
        stdout=subprocess.DEVNULL,
        check=False,
    )
    if done.returncode not in (0, 2):
        raise ValueError(f"suite {command} could not finish (exit {done.returncode})")
    if not report.is_file() or not junit.is_file():
        raise ValueError(f"suite {command} returned without its JSON and JUnit reports")
    return done.returncode


def evaluate(results: Path, output: Path) -> int:
    output.mkdir(parents=True, exist_ok=False)
    evaluation = output / "evaluation.json"
    evidence = output / "evidence.zip"
    evaluated = run_suite(
        "evaluate", [str(results), "--id", BENCHMARK, "--evidence", str(evidence)],
        evaluation, output / "evaluation.junit.xml",
    )
    # The report exists for a completed failure, so the policy can explain it.
    gated = run_suite(
        "gate", [str(evaluation), str(POLICY)],
        output / "gate.json", output / "gate.junit.xml",
    )
    verified = subprocess.run(
        [sys.executable, "-m", "omicsbench", "evidence", "verify", str(evidence)],
        stdout=subprocess.PIPE,
        text=True,
        encoding="utf-8",
        check=False,
    )
    if verified.returncode != 0:
        raise ValueError("evidence verification failed")
    (output / "evidence-verification.json").write_text(verified.stdout, encoding="utf-8")
    print(f"{BENCHMARK}: evaluate={evaluated}, gate={gated}, evidence verified")
    return max(evaluated, gated)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--example", choices=("reference", "collapsed"))
    inputs.add_argument("--results", type=Path, help="Existing directory with processed results for singlecell-001")
    parser.add_argument("--output", type=Path, required=True, help="New directory for the reports and evidence")
    try:
        args = parser.parse_args()
    except SystemExit as error:
        # Reserve exit 2 for a completed evaluation or policy failure.
        return 0 if error.code == 0 else 1
    try:
        if args.results is not None:
            return evaluate(args.results, args.output)
        with TemporaryDirectory(prefix="openomicsbench-labels-") as directory:
            results = Path(directory)
            write_example(results, args.example)
            return evaluate(results, args.output)
    except (OSError, ValueError) as error:
        print(f"OpenOmicsBench CI example: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
