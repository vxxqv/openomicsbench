"""Command-line access to the bundled ranking cases and user-supplied scores."""

import csv
from importlib.resources import as_file, files
from io import StringIO
import json
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

from .benchmark_lab import load_case, load_csv_case, score_case, score_csv


def bundled_cases():
    """Yield validated bundled cases in a stable order in source and wheels."""
    library = files("omicsbench").joinpath("benchmark_cases")
    for resource in sorted(library.iterdir(), key=lambda entry: entry.name):
        if resource.is_file() and resource.name.endswith(".json"):
            with as_file(resource) as path:
                case = load_case(path)
            if resource.name != f"{case['id']}.json":
                raise ValueError(f"Benchmark case ID does not match {resource.name}.")
            yield case


def _csv_arguments(command, required=False):
    command.add_argument("--truth", type=Path, required=required, help="CSV with feature_id and is_signal (0 or 1).")
    command.add_argument(
        "--method", action="append", required=required, metavar="NAME=PATH",
        help="A named CSV with feature_id and score. Repeat for multiple methods.",
    )
    command.add_argument("--groups", type=Path, help="Optional CSV with feature_id and group.")


def add_lab_parser(commands):
    lab = commands.add_parser("lab", help="Explore ranking cases or compare your own score tables.")
    actions = lab.add_subparsers(dest="lab_command", required=True)
    actions.add_parser("list", help="List the bundled synthetic cases.")
    run = actions.add_parser("run", help="Report metrics for a bundled case.")
    run.add_argument("id", help="Stable benchmark case identifier.")
    run.add_argument("--threshold", type=float, default=0.5, help="Call scores at or above this cutoff.")
    export = actions.add_parser("export", help="Print the case, including truth labels and scores, as JSON.")
    export.add_argument("id", help="Stable benchmark case identifier.")
    export.add_argument("--tables", type=Path, metavar="ARCHIVE.zip", help="Write truth, group, and method CSVs to a new ZIP.")
    score = actions.add_parser("score", help="Score CSV tables against binary truth.")
    _csv_arguments(score, required=True)
    score.add_argument("--threshold", type=float, default=0.5, help="Call scores at or above this cutoff.")
    for analysis in (run, score):
        analysis.add_argument("--json", dest="lab_report_path", type=Path, metavar="REPORT.json",
                              help="Write the report to a new UTF-8 JSON file.")
        analysis.add_argument("--top-k", type=int, help="Report the fair precision range at this shortlist size.")
        analysis.add_argument(
            "--bootstrap", type=int, default=0, metavar="REPLICATES",
            help="Estimate paired AP differences against the first method using 1 to 2000 draws.",
        )
        analysis.add_argument("--seed", type=int, default=0, help="Seed for the paired draws.")
    audit = actions.add_parser("audit", help="Inspect feature groups, tied scores, and repeated rankings.")
    calibrate = actions.add_parser("calibrate", help="Check the reliability of submitted probabilities.")
    choose = actions.add_parser("choose", help="Find feasible cutoffs under explicit error and accuracy constraints.")
    holdout = actions.add_parser("holdout", help="Choose cutoffs on tuning rows and evaluate them on held-out rows.")
    for tool in (audit, calibrate, choose, holdout):
        tool.add_argument("id", nargs="?", help="Bundled case ID, or use --truth and --method.")
        _csv_arguments(tool)
    calibrate.add_argument("--bins", type=int, default=10, help="Number of equal-width probability intervals.")
    for tool in (choose, holdout):
        tool.add_argument("--min-precision", type=float, help="Required precision between 0 and 1.")
        tool.add_argument("--min-recall", type=float, help="Required recall between 0 and 1.")
        tool.add_argument("--max-fp", type=int, help="Maximum number of false positives.")
        tool.add_argument("--prefer", choices=["f1", "precision", "recall"], default="f1")
    split_options = holdout.add_mutually_exclusive_group()
    split_options.add_argument("--split", type=Path, help="CSV assigning each feature_id to tune or test in split.")
    split_options.add_argument("--test-fraction", type=float, help="Fraction sampled per class for test (default 0.30).")
    holdout.add_argument("--seed", type=int, help="Seed for the automatic split (default 0).")

    guard = actions.add_parser("guard", help="Check metric drops between aligned ranking reports.")
    guard.add_argument("baseline", type=Path, help="Baseline scoring report JSON.")
    guard.add_argument("candidate", type=Path, help="Candidate scoring report JSON.")
    guard.add_argument(
        "--max-drop", action="append", required=True, metavar="METRIC=VALUE",
        help="Maximum tolerated metric decrease. Repeat to check multiple metrics.",
    )
    guard.add_argument("--baseline-method", help="Method to select from the baseline report.")
    guard.add_argument("--candidate-method", help="Method to select from the candidate report.")


def _method_paths(specifications):
    methods = {}
    for spec in specifications:
        name, separator, file_name = spec.partition("=")
        name = name.strip()
        if not separator or not name or not file_name.strip():
            raise ValueError("Give each --method as NAME=PATH.")
        if name in methods:
            raise ValueError(f"Duplicate method name: {name}")
        methods[name] = Path(file_name)
    return methods


def _get_case(case_id):
    for case in bundled_cases():
        if case["id"] == case_id:
            return case
    raise ValueError(f"Unknown benchmark case: {case_id}. Run 'omicsbench lab list'.")


def _csv_text(header, rows):
    output = StringIO()
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(header)
    writer.writerows(rows)
    return output.getvalue()


def _export_tables(case, path):
    identifiers = [entry["feature_id"] for entry in case["features"]]
    files = [
        ("truth.csv", _csv_text(("feature_id", "is_signal"), (
            (entry["feature_id"], entry["is_signal"]) for entry in case["features"]
        ))),
        ("groups.csv", _csv_text(("feature_id", "group"), (
            (entry["feature_id"], entry["group"]) for entry in case["features"]
        ))),
    ]
    names = {}
    for index, method in enumerate(case["methods"], 1):
        name = f"scores/method-{index:02d}.csv"
        names[method["name"]] = name
        files.append((name, _csv_text(("feature_id", "score"), (
            (identifier, method["scores"][identifier]) for identifier in identifiers
        ))))
    manifest = {"schema_version": 1, "id": case["id"], "truth": "truth.csv",
                "groups": "groups.csv", "methods": names, "provenance": case["provenance"]}
    with ZipFile(path, "x", compression=ZIP_DEFLATED) as archive:
        for name, content in files:
            archive.writestr(name, content)
        archive.writestr("manifest.json", json.dumps(manifest, indent=2) + "\n")
    return {"archive": str(path), **manifest}


def run_lab_command(args):
    if args.lab_command == "guard":
        from .lab_regression import compare_files
        return compare_files(
            args.baseline, args.candidate, args.max_drop,
            baseline_method=args.baseline_method, candidate_method=args.candidate_method,
        )
    options = {}
    if args.lab_command in {"run", "score"}:
        options = {"threshold": args.threshold, "top_k": args.top_k,
                   "bootstrap_samples": args.bootstrap, "seed": args.seed}
    if args.lab_command == "score":
        return score_csv(args.truth, _method_paths(args.method), groups_path=args.groups, **options)
    if args.lab_command == "list":
        return [
            {
                "id": case["id"],
                "title": case["title"],
                "description": case["description"],
                "feature_count": len(case["features"]),
                "method_count": len(case["methods"]),
            }
            for case in bundled_cases()
        ]
    if args.lab_command == "export":
        case = _get_case(args.id)
        return _export_tables(case, args.tables) if args.tables else case
    if args.lab_command == "run":
        return score_case(_get_case(args.id), **options)
    if args.id:
        if args.truth or args.method or args.groups:
            raise ValueError("Choose a bundled case or local CSV tables.")
        case = _get_case(args.id)
    else:
        if not args.truth or not args.method:
            raise ValueError("Provide a case ID or both --truth and --method.")
        case = load_csv_case(args.truth, _method_paths(args.method), groups_path=args.groups)
    if args.lab_command == "audit":
        from .lab_audit import audit_case
        return audit_case(case)
    if args.lab_command == "calibrate":
        from .lab_calibration import calibrate_case
        return calibrate_case(case, bins=args.bins)
    decision_options = {
        "min_precision": args.min_precision,
        "min_recall": args.min_recall,
        "max_false_positives": args.max_fp,
        "prefer": args.prefer,
    }
    if args.lab_command == "holdout":
        from .lab_holdout import evaluate_holdout, load_split
        split = load_split(args.split) if args.split is not None else None
        return evaluate_holdout(case, split=split, test_fraction=args.test_fraction, seed=args.seed, **decision_options)
    from .lab_decisions import choose_thresholds
    return choose_thresholds(score_case(case), **decision_options)
