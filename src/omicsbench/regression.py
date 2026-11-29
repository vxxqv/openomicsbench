"""Detect status and metric regressions between benchmark reports."""
from __future__ import annotations

import json
import math
from pathlib import Path

from .suite import _summary


TRACKED_METRICS = ("spearman_logfc", "top_k_jaccard", "sign_concordance", "precision", "recall", "f1", "protein_recall", "residue_coverage", "adjusted_rand_index", "normalized_mutual_information", "purity", "coverage", "interval_precision", "interval_recall", "interval_f1", "base_precision", "base_recall", "base_f1", "accuracy", "macro_f1", "classified_precision", "classified_recall", "unclassified_recall")


def _reject_constant(value: str):
    raise ValueError(f"non-finite JSON value {value}")


def read_report(path: Path) -> dict:
    try:
        report = json.loads(Path(path).read_text(encoding="utf-8"), parse_constant=_reject_constant)
    except (json.JSONDecodeError, UnicodeDecodeError) as error:
        raise ValueError(f"{path}: invalid JSON report: {error}") from None
    if not isinstance(report, dict) or report.get("operation") not in {"validate", "compare", "matrix", "evaluate", "evaluate_matrix"}:
        raise ValueError(f"{path}: unsupported OpenOmicsBench report")
    if not isinstance(report.get("results"), list):
        raise ValueError(f"{path}: report results must be a list")
    return report


def _case_key(operation: str, item: dict) -> str:
    dataset_id = item.get("id")
    if not isinstance(dataset_id, str) or not dataset_id:
        raise ValueError("report result is missing a benchmark ID")
    if operation in {"matrix", "evaluate_matrix"}:
        method = item.get("method")
        if not isinstance(method, str) or not method:
            raise ValueError(f"{dataset_id}: matrix result is missing its method")
        return f"{method}/{dataset_id}"
    return dataset_id


def _cases(report: dict) -> dict[str, dict]:
    cases = {}
    for item in report["results"]:
        if not isinstance(item, dict):
            raise ValueError("report results must contain objects")
        key = _case_key(report["operation"], item)
        if key in cases:
            raise ValueError(f"duplicate report case: {key}")
        cases[key] = item
    return cases


def _measurements(item: dict) -> dict[str, float]:
    details = item.get("details")
    if not isinstance(details, dict):
        return {}
    metrics = details.get("metrics", {})
    genes = details.get("genes", {})
    if not isinstance(metrics, dict) or not isinstance(genes, dict):
        raise ValueError(f"{item.get('id', 'case')}: metrics and genes must be objects")
    values = {name: metrics.get(name) for name in TRACKED_METRICS}
    values["coverage"] = metrics.get("coverage", genes.get("coverage"))
    result = {}
    for name, value in values.items():
        if value is None:
            continue
        if not isinstance(value, (int, float)) or isinstance(value, bool) or not math.isfinite(value):
            raise ValueError(f"{item.get('id', 'case')}: {name} must be finite")
        result[name] = float(value)
    return result


def _case_changes(prior: dict, current: dict, tolerance: float) -> tuple[dict[str, float], list[str], list[str]]:
    reasons = []
    if prior.get("status") in {"pass", "skipped"} and current.get("status") == "fail":
        reasons.append(f"status changed from {prior.get('status')} to fail")
    old_values = _measurements(prior)
    new_values = _measurements(current)
    deltas = {}
    for name in sorted(old_values.keys() & new_values.keys()):
        delta = new_values[name] - old_values[name]
        if not math.isfinite(delta):
            raise ValueError(f"{prior['id']}: {name} change is outside the finite range")
        deltas[name] = delta
        if delta < -tolerance:
            reasons.append(f"{name} decreased by {abs(delta):.6g}")
    return deltas, reasons, sorted(old_values.keys() - new_values.keys())


def compare_reports(
    baseline_path: Path,
    candidate_path: Path,
    absolute_tolerance: float = 0.0,
    allow_missing: bool = False,
) -> dict:
    if not math.isfinite(absolute_tolerance) or absolute_tolerance < 0:
        raise ValueError("absolute tolerance must be finite and zero or greater")
    baseline = read_report(baseline_path)
    candidate = read_report(candidate_path)
    if baseline["operation"] != candidate["operation"]:
        raise ValueError("baseline and candidate report operations differ")
    before = _cases(baseline)
    after = _cases(candidate)
    results = []
    for key in sorted(before):
        prior = before[key]
        current = after.get(key)
        reasons = []
        deltas = {}
        if current is None:
            if not allow_missing:
                reasons.append("case is missing from the candidate report")
            candidate_status = "missing"
        else:
            candidate_status = current.get("status")
            deltas, reasons, _ = _case_changes(prior, current, absolute_tolerance)
        results.append({
            "id": key,
            "status": "fail" if reasons else "pass",
            "baseline_status": prior.get("status"),
            "candidate_status": candidate_status,
            "metric_deltas": deltas,
            "reason": "; ".join(reasons),
        })
    added = sorted(set(after) - set(before))
    return {
        "operation": "regress",
        "baseline": str(Path(baseline_path)),
        "candidate": str(Path(candidate_path)),
        "source_operation": baseline["operation"],
        "absolute_tolerance": absolute_tolerance,
        "allow_missing": allow_missing,
        "summary": {**_summary(results), "added": len(added), "missing": len(set(before) - set(after))},
        "added_cases": added,
        "results": results,
    }
