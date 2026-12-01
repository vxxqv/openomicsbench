"""Compare evaluation reports on a common reference and enforce metric budgets."""

import math
import re

from .benchmark_lab import load_case


_RANKING = {"average_precision", "auroc"}
_CUTOFF = {"f1", "precision", "recall", "specificity"}
_OTHER = {"top_k_precision", "worst_group_recall"}
_HASH = re.compile(r"[a-f0-9]{64}")


def _finite_metric(value, key):
    if value is None:
        return None
    if type(value) not in (float, int) or not 0 <= value <= 1:
        raise ValueError(f"{key} must be a finite measurement from 0 to 1 or null.")
    return value


def _methods(report):
    if not isinstance(report, dict) or type(report.get("schema_version")) is not int or report["schema_version"] != 1:
        raise ValueError("Expected a version 1 Lab scoring report.")
    fingerprint = report.get("truth_fingerprint_sha256")
    if not isinstance(fingerprint, str) or not _HASH.fullmatch(fingerprint):
        raise ValueError("The report requires a valid truth fingerprint. Export a current Lab scoring report.")
    for field in ("feature_count", "positive_count", "negative_count"):
        if type(report.get(field)) is not int or report[field] < 0:
            raise ValueError(f"The report requires a nonnegative integer {field}.")
    if not report["feature_count"] or report["positive_count"] + report["negative_count"] != report["feature_count"]:
        raise ValueError("Report feature counts are inconsistent.")
    methods = {}
    entries = report.get("methods")
    if not isinstance(entries, list) or not entries:
        raise ValueError("The report requires at least one method.")
    for entry in entries:
        if not isinstance(entry, dict) or not isinstance(entry.get("name"), str) or not entry["name"].strip():
            raise ValueError("Each report method requires a name.")
        name = entry["name"]
        if name in methods:
            raise ValueError(f"Duplicate method name in report: {name}.")
        methods[name] = entry
    return methods


def _budgets(specifications):
    budgets = {}
    for item in specifications:
        key, equals, raw = item.partition("=")
        if not equals or key not in _RANKING | _CUTOFF | _OTHER:
            raise ValueError(f"Unknown metric budget: {item!r}.")
        if key in budgets:
            raise ValueError(f"Repeated metric budget: {key}.")
        try:
            value = float(raw)
        except ValueError as error:
            raise ValueError(f"Invalid drop budget: {item!r}.") from error
        budgets[key] = _finite_metric(value, key)
    if not budgets:
        raise ValueError("Provide a maximum drop for at least one metric.")
    return budgets


def _cutoff_metric(point, name, cutoff):
    if not isinstance(point, dict) or type(point.get("threshold")) not in (int, float):
        raise ValueError(f"The {name} metric requires an operating point with a numeric cutoff.")
    if point["threshold"] != cutoff:
        raise ValueError(f"The {name} metric uses a different score cutoff.")
    return _finite_metric(point[name], name)


def _metric(method, name, cutoff):
    if name in _RANKING:
        return _finite_metric(method[name], name)
    if name == "top_k_precision":
        top_k = method.get("top_k")
        if not isinstance(top_k, dict) or type(top_k.get("k")) is not int or top_k["k"] < 1:
            raise ValueError("Both reports require a top-k shortlist for this metric.")
        return _finite_metric(top_k["expected_precision"], name)
    if name == "worst_group_recall":
        groups = method.get("groups")
        if not isinstance(groups, list) or not groups:
            return None
        values = []
        for group in groups:
            if not isinstance(group, dict) or type(group.get("positive_count")) is not int or group["positive_count"] < 0:
                raise ValueError("Each group requires a positive count.")
            if group["positive_count"] > 0:
                values.append(_cutoff_metric(group.get("at_threshold"), "recall", cutoff))
        return min(values) if values and all(value is not None for value in values) else None
    return _cutoff_metric(method.get("at_threshold"), name, cutoff)


def compare_reports(baseline, candidate, max_drop, *, baseline_method=None, candidate_method=None):
    """Apply maximum tolerated declines to aligned saved method reports."""
    old_methods = _methods(baseline)
    new_methods = _methods(candidate)
    budgets = _budgets(max_drop)
    identity_fields = ("truth_fingerprint_sha256", "feature_count", "positive_count", "negative_count")
    if any(baseline[key] != candidate[key] for key in identity_fields):
        raise ValueError("The reports must use identical feature IDs, labels, and groups.")
    if (baseline_method is None) != (candidate_method is None):
        raise ValueError("Specify both method names when comparing a selected pair.")
    if baseline_method is not None:
        if baseline_method not in old_methods or candidate_method not in new_methods:
            raise ValueError("A selected method is absent from its report.")
        pairs = [(baseline_method, candidate_method)]
    else:
        if old_methods.keys() != new_methods.keys():
            raise ValueError("Use matching method names or choose a baseline and candidate pair.")
        pairs = [(name, name) for name in sorted(old_methods)]

    threshold = baseline.get("threshold")
    if budgets.keys() & (_CUTOFF | {"worst_group_recall"}):
        current_threshold = candidate.get("threshold")
        if (type(threshold) not in (int, float) or not math.isfinite(threshold)
                or type(current_threshold) not in (int, float) or threshold != current_threshold):
            raise ValueError("Cutoff metrics require the same finite score cutoff in both reports.")

    checked = []
    for before, after in pairs:
        old, new = old_methods[before], new_methods[after]
        for metric, budget in budgets.items():
            initial, observed = _metric(old, metric, threshold), _metric(new, metric, threshold)
            if metric == "top_k_precision" and old["top_k"]["k"] != new["top_k"]["k"]:
                raise ValueError("Top-k precision requires the same shortlist size in both reports.")
            delta = None if initial is None or observed is None else observed - initial
            passing = delta is not None and (delta >= -budget or math.isclose(delta, -budget, rel_tol=0, abs_tol=1e-12))
            checked.append({
                "baseline_method": before, "candidate_method": after, "metric": metric,
                "baseline": initial, "candidate": observed, "delta": delta, "max_drop": budget,
                "status": "pass" if passing else "fail",
                "reason": "undefined" if delta is None else "within_budget" if passing else "drop_exceeds_budget",
            })
    return {
        "schema_version": 1,
        "operation": "guard",
        "status": "pass" if all(row["status"] == "pass" for row in checked) else "fail",
        **{key: baseline[key] for key in identity_fields},
        "checks": checked,
    }


def compare_files(baseline, candidate, max_drop, **options):
    return compare_reports(load_case(baseline), load_case(candidate), max_drop, **options)
