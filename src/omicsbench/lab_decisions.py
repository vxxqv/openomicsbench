"""Select feasible operating thresholds from binary ranking sweep reports."""

from __future__ import annotations

from itertools import groupby
from operator import itemgetter

from .benchmark_lab import _confusion, _finite_number


_PREFERENCES = ("f1", "precision", "recall")
_FRONTIER_FIELDS = ("threshold", "tp", "fp", "precision", "recall")


def _minimum(value: float | None, name: str) -> float | None:
    if value is not None and (type(value) not in (int, float) or not 0 <= value <= 1):
        raise ValueError(f"{name} must be a number from 0 to 1")
    return value


def _sweep(method: dict, positives: int, negatives: int) -> list[dict]:
    context = f"method {method.get('name')!r} sweep"
    raw = method.get("sweep")
    if not isinstance(raw, list) or len(raw) < 2:
        raise ValueError(f"{context} requires a no-calls point and observed thresholds")

    points = []
    previous_threshold = None
    previous_tp = previous_fp = 0
    for index, entry in enumerate(raw):
        if not isinstance(entry, dict):
            raise ValueError(f"{context} entries must be objects")
        threshold, tp, fp = (entry.get(key) for key in ("threshold", "tp", "fp"))
        if type(tp) is not int or type(fp) is not int:
            raise ValueError(f"{context} true and false positive counts must be integers")
        if index == 0:
            if threshold is not None or tp != 0 or fp != 0:
                raise ValueError(f"{context} must start with the no-calls point")
        else:
            threshold = _finite_number(threshold, f"{context} threshold")
            if previous_threshold is not None and threshold >= previous_threshold:
                raise ValueError(f"{context} thresholds must strictly descend")
            if not (previous_tp <= tp <= positives and previous_fp <= fp <= negatives):
                raise ValueError(f"{context} cumulative counts are out of order or out of range")
            if tp + fp == previous_tp + previous_fp:
                raise ValueError(f"{context} each observed threshold must add at least one call")
        point = _confusion(threshold, tp, fp, positives, negatives)
        if any(key not in entry or entry[key] != value for key, value in point.items()):
            raise ValueError(f"{context} has inconsistent confusion counts or rates")
        points.append(point)
        previous_threshold, previous_tp, previous_fp = threshold, tp, fp

    if previous_tp != positives or previous_fp != negatives:
        raise ValueError(f"{context} must end with the all-calls point")
    return points


def _feasible(point: dict, constraints: dict) -> bool:
    precision = constraints["min_precision"]
    recall = constraints["min_recall"]
    false_positives = constraints["max_false_positives"]
    return (
        (precision is None or (point["precision"] is not None and point["precision"] >= precision))
        and (recall is None or (point["recall"] is not None and point["recall"] >= recall))
        and (false_positives is None or point["fp"] <= false_positives)
    )


def _selection_key(point: dict, preference: str) -> tuple:
    metric = point[preference]
    threshold = point["threshold"]
    return (
        metric if metric is not None else 0,
        point["tp"],
        -point["fp"],
        threshold if threshold is not None else float("inf"),
    )


def _frontier(points: list[dict], constraints: dict) -> list[dict]:
    frontier = []
    best_tp = -1
    for _, bucket in groupby(points, key=itemgetter("fp")):
        # Equal-FP points are contiguous and only the one with most TP is efficient.
        point = max(bucket, key=itemgetter("tp"))
        if point["tp"] > best_tp:
            frontier.append({
                **{key: point[key] for key in _FRONTIER_FIELDS},
                "feasible": _feasible(point, constraints),
            })
            best_tp = point["tp"]
    return frontier


def choose_thresholds(
    report: dict,
    *,
    min_precision: float | None = None,
    min_recall: float | None = None,
    max_false_positives: int | None = None,
    prefer: str = "f1",
) -> dict:
    """Choose one eligible threshold per method using its complete observed sweep.

    Requested rate floors require defined rates. The no-calls point uses a
    null threshold and can qualify when its constraints are met. A method
    with no eligible point reports ``unattainable`` and a null selection.

    Maximize the preferred rate, then true positives, then minimize false
    positives and choose the most conservative cutoff. Undefined preferred
    rates rank as zero for selection only. The frontier maximizes TP and
    minimizes FP across the unconstrained sweep. The endpoints are included
    separately even when they are dominated.
    """
    if prefer not in _PREFERENCES:
        raise ValueError("prefer must be f1, precision, or recall")
    if max_false_positives is not None and (
        type(max_false_positives) is not int or max_false_positives < 0
    ):
        raise ValueError("max_false_positives must be a nonnegative integer")

    constraints = {
        "min_precision": _minimum(min_precision, "min_precision"),
        "min_recall": _minimum(min_recall, "min_recall"),
        "max_false_positives": max_false_positives,
    }
    version = report.get("schema_version") if isinstance(report, dict) else None
    if type(version) is not int or version != 1:
        raise ValueError("threshold selection requires a schema_version 1 scoring report")
    positives, negatives = (report.get(key) for key in ("positive_count", "negative_count"))
    if any(type(count) is not int or count < 0 for count in (positives, negatives)):
        raise ValueError("scoring report requires nonnegative integer class counts")
    methods = report.get("methods")
    if not isinstance(methods, list) or not methods:
        raise ValueError("scoring report requires at least one method")

    decisions = []
    for method in methods:
        name = method.get("name") if isinstance(method, dict) else None
        if not isinstance(name, str) or not name.strip():
            raise ValueError("scoring report requires a name for each method")
        points = _sweep(method, positives, negatives)
        eligible = [point for point in points if _feasible(point, constraints)]
        selected = max(eligible, key=lambda point: _selection_key(point, prefer), default=None)
        status = "unattainable"
        if selected is not None:
            status = "no_calls" if selected["threshold"] is None else "selected"
        decisions.append({
            "name": name,
            "status": status,
            "feasible_count": len(eligible),
            "threshold_count": len(points),
            "selected": dict(selected) if selected is not None else None,
            "frontier": _frontier(points, constraints),
            "endpoints": {"no_calls": dict(points[0]), "all_calls": dict(points[-1])},
        })
    return {
        "schema_version": 1,
        "id": report.get("id"),
        "constraints": constraints,
        "prefer": prefer,
        "methods": decisions,
    }
