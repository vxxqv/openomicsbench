"""Diagnose the inputs to a binary ranking benchmark."""

from __future__ import annotations

import hashlib
import json
import math
from itertools import combinations, groupby

from .benchmark_lab import score_case


_NEAR_CONSTANT_REL = 1e-9
_NEAR_CONSTANT_ABS = 1e-12


def _class_counts(feature_count: int, positive_count: int) -> dict:
    return {
        "feature_count": feature_count,
        "positive_count": positive_count,
        "negative_count": feature_count - positive_count,
        "prevalence": positive_count / feature_count,
    }


def _score_value(value: int | float) -> float:
    number = float(value)
    return 0.0 if number == 0 else number


def _rank_profile(values: list[float]) -> tuple[list[int], list[dict], int]:
    """Return doubled centered midranks and exact tie buckets, high scores first."""
    score_at = values.__getitem__
    order = sorted(range(len(values)), key=score_at, reverse=True)
    ranks = [0] * len(values)
    tie_buckets = []
    distinct = offset = 0
    for score, bucket in groupby(order, key=score_at):
        indices = list(bucket)
        size = len(indices)
        if size > 1:
            tie_buckets.append({"score": score, "feature_count": size})
        # The occupied one-based ranks average to offset + (size + 1) / 2.
        # Center at (len(values) + 1) / 2 and double to retain exact integer ranks.
        centered_rank = 2 * offset + size - len(values)
        for index in indices:
            ranks[index] = centered_rank
        offset += size
        distinct += 1
    return ranks, tie_buckets, distinct


def _spearman(left: list[int], right: list[int]) -> float | None:
    left_sum_squares = sum(value * value for value in left)
    right_sum_squares = sum(value * value for value in right)
    if not left_sum_squares or not right_sum_squares:
        return None
    product = sum(a * b for a, b in zip(left, right))
    rho = product / math.sqrt(left_sum_squares * right_sum_squares)
    return max(-1.0, min(1.0, rho))


def _fingerprint(features: list[tuple[str, int, str]], scores: dict[str, list[float]]) -> str:
    payload = {
        "format": "openomicsbench/lab-scoring-input-v1",
        "features": features,
        "methods": scores,
    }
    canonical = json.dumps(payload, ensure_ascii=True, allow_nan=False, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(canonical.encode("ascii")).hexdigest()


def _method_flags(summary: dict) -> list[dict]:
    name = summary["name"]
    if summary["constant_scores"]:
        return [{
            "code": "constant_scores", "method": name,
            "message": "Every feature has the same score. Check for a constant export before comparing ranks.",
        }]
    flags = []
    if summary["near_constant_scores"]:
        flags.append({
            "code": "near_constant_scores", "method": name,
            "message": "Score bounds nearly coincide. Check score precision and the cutoff's scale.",
        })
    if summary["tie_bucket_count"]:
        flags.append({
            "code": "tied_scores", "method": name,
            "message": "Some features have equal scores. Use the tie-aware range when a shortlist ends within a tie.",
        })
    return flags


def audit_case(case: dict) -> dict:
    """Return deterministic input diagnostics using the scoring engine's validation.

    The SHA-256 covers literal feature IDs, labels, groups, method names, and
    finite scores as normalized by the engine. Case identifiers, presentation
    metadata, and record ordering are outside the fingerprint.
    """
    validated = score_case(case)
    totals = _class_counts(validated["feature_count"], validated["positive_count"])
    groups = [
        {"group": entry["group"], **_class_counts(entry["feature_count"], entry["positive_count"])}
        for entry in validated["methods"][0]["groups"]
    ]
    flags = []
    if not totals["positive_count"] or not totals["negative_count"]:
        flags.append({
            "code": "single_class_case",
            "message": "Only one truth class is present in the case. AUROC is undefined.",
        })
    for group in groups:
        if not group["positive_count"] or not group["negative_count"]:
            flags.append({
                "code": "single_class_group", "group": group["group"],
                "message": "Only one truth class is present in this group. AUROC is undefined for the group.",
            })

    features = sorted((row["feature_id"], row["is_signal"], row["group"]) for row in case["features"])
    names = sorted(entry["name"] for entry in validated["methods"])
    scores = {method["name"]: method["scores"] for method in case["methods"]}
    coverage = {entry["name"]: entry["coverage"] for entry in validated["methods"]}
    values_by_method = {}
    ranks_by_method = {}
    methods = []
    for name in names:
        values = [_score_value(scores[name][identifier]) for identifier, _, _ in features]
        ranks, tie_buckets, distinct = _rank_profile(values)
        low, high = min(values), max(values)
        summary = {
            "name": name,
            "coverage": coverage[name],
            "score_min": low,
            "score_max": high,
            "distinct_scores": distinct,
            "tie_bucket_count": len(tie_buckets),
            "tied_feature_count": sum(bucket["feature_count"] for bucket in tie_buckets),
            "largest_tie_bucket": max((bucket["feature_count"] for bucket in tie_buckets), default=0),
            "tie_buckets": tie_buckets,
            "constant_scores": distinct == 1,
            "near_constant_scores": distinct > 1 and math.isclose(
                low, high, rel_tol=_NEAR_CONSTANT_REL, abs_tol=_NEAR_CONSTANT_ABS
            ),
        }
        values_by_method[name] = values
        ranks_by_method[name] = ranks
        methods.append(summary)
        flags.extend(_method_flags(summary))

    comparisons = []
    for left, right in combinations(names, 2):
        left_ranks, right_ranks = ranks_by_method[left], ranks_by_method[right]
        identical_scores = values_by_method[left] == values_by_method[right]
        identical_ordering = left_ranks == right_ranks
        pair = [left, right]
        comparisons.append({
            "methods": pair,
            "identical_scores": identical_scores,
            "identical_ordering": identical_ordering,
            "spearman_rho": _spearman(left_ranks, right_ranks),
        })
        if identical_scores:
            flags.append({
                "code": "identical_scores", "methods": pair,
                "message": "Exact scores match for every feature. Check whether both methods use the same export.",
            })
        elif identical_ordering:
            flags.append({
                "code": "identical_ordering", "methods": pair,
                "message": "Ranks and tie groups match. Compare fixed cutoffs on each method's original score scale.",
            })

    return {
        "schema_version": 1,
        "id": validated["id"],
        "fingerprint_sha256": _fingerprint(features, values_by_method),
        **totals,
        "group_count": len(groups),
        "method_count": len(methods),
        "near_constant_tolerance": {"relative": _NEAR_CONSTANT_REL, "absolute": _NEAR_CONSTANT_ABS},
        "groups": groups,
        "methods": methods,
        "comparisons": comparisons,
        "flags": flags,
    }
