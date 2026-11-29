"""Pair benchmark evaluations against the same reference manifests."""

from __future__ import annotations

import math
import random
import re
from collections import Counter
from itertools import chain
from pathlib import Path
from statistics import fmean, quantiles

from .regression import _case_changes, _cases, read_report
from .suite import _summary


_REFERENCE_FIELDS = ("assay", "comparator", "benchmark_manifest_sha256")
_SHA256 = re.compile(r"[0-9a-f]{64}")
_RESAMPLES = 1000
_RESAMPLE_SEED = 0


def _reference_fields(item: dict) -> tuple[str, str, str] | None:
    assay, comparator, manifest = (item.get(field) for field in _REFERENCE_FIELDS)
    if not all(isinstance(value, str) and value for value in (assay, comparator, manifest)):
        return None
    if not _SHA256.fullmatch(manifest):
        return None
    return assay, comparator, manifest


def _compare_pair(identifier: str, prior: dict | None, current: dict | None, tolerance: float) -> dict:
    result = {
        "id": identifier,
        "baseline_status": prior["status"] if prior is not None else "missing",
        "candidate_status": current["status"] if current is not None else "missing",
        "metric_deltas": {},
    }
    if prior is None:
        return {**result, "status": "skipped", "pairing": "added", "reason": "candidate-only case"}
    if current is None:
        return {**result, "status": "fail", "pairing": "missing", "reason": "baseline case absent from candidate"}

    before = _reference_fields(prior)
    after = _reference_fields(current)
    if before is None or after is None:
        return {**result, "status": "fail", "pairing": "incompatible",
                "reason": "both cases must declare an assay, comparator and valid reference manifest SHA-256"}
    if before != after:
        changed = [name for name, old, new in zip(_REFERENCE_FIELDS, before, after) if old != new]
        return {**result, "status": "fail", "pairing": "incompatible",
                "reason": f"reference comparison fields changed: {', '.join(changed)}"}

    deltas, reasons, missing_metrics = _case_changes(prior, current, tolerance)
    if missing_metrics:
        reasons.append(f"candidate is missing baseline metrics: {', '.join(missing_metrics)}")
    return {
        **result,
        "assay": before[0],
        "comparator": before[1],
        "benchmark_manifest_sha256": before[2],
        "status": "fail" if reasons else "pass",
        "pairing": "matched",
        "metric_deltas": deltas,
        "reason": "; ".join(reasons),
    }


def _delta_summary(values: list[float]) -> dict:
    mean_interval = None
    if len(values) > 1:
        rng = random.Random(_RESAMPLE_SEED)
        means = [fmean(rng.choices(values, k=len(values))) for _ in range(_RESAMPLES)]
        cutoffs = quantiles(means, n=40, method="inclusive")
        mean_interval = [cutoffs[0], cutoffs[-1]]
    return {
        "pairs": len(values),
        "mean_delta": fmean(values),
        "min_delta": min(values),
        "max_delta": max(values),
        "mean_resampling_interval_95": mean_interval,
    }


def compare_runs(baseline_path: Path, candidate_path: Path, absolute_tolerance: float = 0.0) -> dict:
    """Report paired metric changes and exclude incompatible benchmark cases."""
    if not math.isfinite(absolute_tolerance) or absolute_tolerance < 0:
        raise ValueError("absolute tolerance must be finite and zero or greater")
    baseline = read_report(baseline_path)
    candidate = read_report(candidate_path)
    if baseline["operation"] != "evaluate" or candidate["operation"] != "evaluate":
        raise ValueError("compare-runs requires two reports from suite evaluate")
    before = _cases(baseline)
    after = _cases(candidate)
    if not before:
        raise ValueError("baseline evaluation has no cases")
    for identifier, item in chain(before.items(), after.items()):
        if item.get("status") not in ("pass", "fail", "skipped"):
            raise ValueError(f"{identifier}: expected a pass, fail or skipped evaluation status")

    results = []
    deltas_by_metric: dict[tuple[str, str, str], list[float]] = {}
    for identifier in sorted(before.keys() | after.keys()):
        result = _compare_pair(identifier, before.get(identifier), after.get(identifier), absolute_tolerance)
        results.append(result)
        for metric, delta in result["metric_deltas"].items():
            group = result["assay"], result["comparator"], metric
            deltas_by_metric.setdefault(group, []).append(delta)

    assays: dict[str, dict] = {}
    for (assay, comparator, metric), values in sorted(deltas_by_metric.items()):
        assays.setdefault(assay, {}).setdefault(comparator, {})[metric] = _delta_summary(values)

    pairings = Counter(result["pairing"] for result in results)
    return {
        "schema_version": "1.0",
        "operation": "compare_runs",
        "baseline": str(baseline_path),
        "candidate": str(candidate_path),
        "baseline_run_fingerprint": baseline.get("run_fingerprint"),
        "candidate_run_fingerprint": candidate.get("run_fingerprint"),
        "absolute_tolerance": absolute_tolerance,
        "resampling": {"unit": "paired_benchmark_case", "draws": _RESAMPLES, "seed": _RESAMPLE_SEED},
        "summary": {**_summary(results), **{key: pairings[key] for key in ("matched", "added", "missing", "incompatible")}},
        "assays": assays,
        "results": results,
    }
