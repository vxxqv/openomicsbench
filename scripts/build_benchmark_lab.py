"""Publish the same benchmark inputs used by the installed Python tool."""

import argparse
import json
from pathlib import Path

from omicsbench.benchmark_lab import score_case
from omicsbench.lab_audit import audit_case
from omicsbench.lab_calibration import calibrate_case
from omicsbench.lab_cli import bundled_cases
from omicsbench.lab_holdout import evaluate_holdout
from omicsbench.studio_cli import studio_html


def build(output: Path) -> None:
    cases = [{
        "case": case,
        "report": score_case(case),
        "calibration": calibrate_case(case, bins=5),
        "audit": audit_case(case),
        "holdout": evaluate_holdout(
            case, test_fraction=0.3, seed=11, min_precision=0.65, min_recall=0.25,
        ),
    } for case in bundled_cases()]
    if not cases:
        raise ValueError("No bundled benchmark cases found.")
    output.mkdir(parents=True, exist_ok=True)
    (output / "studio.html").write_text(studio_html(), encoding="utf-8", newline="\n")
    asset = {"schema_version": 1, "cases": cases}
    (output / "benchmark-lab.json").write_text(
        json.dumps(asset, ensure_ascii=False, allow_nan=False, separators=(",", ":")) + "\n",
        encoding="utf-8", newline="\n",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Directory for the browser asset.")
    build(parser.parse_args().output)
