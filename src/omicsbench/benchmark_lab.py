"""Evaluate binary rankings against exactly aligned feature labels."""

from __future__ import annotations

import csv
import hashlib
import json
import math
import random
from collections.abc import Mapping
from itertools import groupby
from operator import itemgetter
from pathlib import Path
from statistics import quantiles


_MAX_BOOTSTRAP_SAMPLES = 2_000


def _unique_json_object(pairs: list[tuple[str, object]]) -> dict:
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key {key!r}")
        result[key] = value
    return result


def _invalid_json_number(value: str) -> None:
    raise ValueError(f"invalid JSON number {value!r}")


def load_case(path: str | Path) -> dict:
    """Read a benchmark case without silently discarding duplicate keys."""
    with Path(path).open(encoding="utf-8-sig") as stream:
        try:
            case = json.load(
                stream, object_pairs_hook=_unique_json_object, parse_constant=_invalid_json_number
            )
        except ValueError as error:
            raise ValueError(f"{path}: {error}") from error
    if not isinstance(case, dict):
        raise ValueError(f"{path}: case must be a JSON object")
    return case


def _text(value: object, field: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{field} must be a non-empty string")
    return value


def _finite_number(value: object, field: str, *, from_csv: bool = False) -> float:
    if not from_csv and type(value) not in (int, float):
        raise ValueError(f"{field} must be a finite number")
    try:
        result = float(value)
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError(f"{field} must be a finite number") from error
    if not math.isfinite(result):
        raise ValueError(f"{field} must be a finite number")
    return result


def _insert_unique(data: dict, identifier: str, value: object, context: str) -> None:
    if identifier in data:
        raise ValueError(f"{context}: duplicate feature_id {identifier!r}")
    data[identifier] = value


def _read_feature_column(path: str | Path, column: str) -> dict:
    with Path(path).open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.reader(stream, strict=True)
        try:
            header = next(reader, [])
            if len(header) != 2 or set(header) != {"feature_id", column}:
                raise ValueError(f"{path}: expected exactly the columns feature_id,{column}")
            id_index = header.index("feature_id")
            value_index = header.index(column)
            features = {}
            for row in reader:
                context = f"{path}:{reader.line_num}"
                if len(row) != 2:
                    raise ValueError(f"{context}: expected exactly two fields")
                identifier = _text(row[id_index], f"{context}: feature_id")
                value = row[value_index]
                if column == "is_signal":
                    if value not in ("0", "1"):
                        raise ValueError(f"{context}: is_signal must be 0 or 1")
                    value = int(value)
                elif column == "score":
                    value = _finite_number(value, f"{context}: score", from_csv=True)
                else:
                    value = _text(value, f"{context}: group")
                _insert_unique(features, identifier, value, context)
        except csv.Error as error:
            raise ValueError(f"{path}:{reader.line_num}: invalid CSV: {error}") from error
    if not features:
        raise ValueError(f"{path}: no feature rows")
    return features


def _ratio(numerator: int | float, denominator: int) -> float | None:
    return numerator / denominator if denominator else None


def _confusion(
    threshold: float | None, tp: int, fp: int, positives: int, negatives: int
) -> dict:
    tn, fn = negatives - fp, positives - tp
    return {
        "threshold": threshold,
        "tp": tp,
        "fp": fp,
        "tn": tn,
        "fn": fn,
        "precision": _ratio(tp, tp + fp),
        "recall": _ratio(tp, positives),
        "specificity": _ratio(tn, negatives),
        "f1": _ratio(2 * tp, 2 * tp + fp + fn),
    }


def _ranking(
    rows: list[tuple[int, float]], threshold: float, *, include_sweep: bool, top_k: int | None = None
) -> dict:
    positives = sum(label for label, _ in rows)
    negatives = len(rows) - positives
    tp = fp = fixed_tp = fixed_fp = twice_concordant = 0
    precision_terms = []
    sweep = [_confusion(None, 0, 0, positives, negatives)] if include_sweep else []
    boundary = None
    by_score = groupby(sorted(rows, key=itemgetter(1), reverse=True), key=itemgetter(1))
    for score, tied_rows in by_score:
        tied_labels = [label for label, _ in tied_rows]
        tie_size = len(tied_labels)
        tied_positives = sum(tied_labels)
        tied_negatives = tie_size - tied_positives
        previous_calls = tp + fp
        tp += tied_positives
        fp += tied_negatives
        if top_k is not None and previous_calls < top_k <= tp + fp:
            boundary_slots = top_k - previous_calls
            fixed_positives = tp - tied_positives
            minimum = fixed_positives + max(0, boundary_slots - tied_negatives)
            expected = fixed_positives + boundary_slots * tied_positives / tie_size
            maximum = fixed_positives + min(boundary_slots, tied_positives)
            boundary = {
                "k": top_k,
                "boundary_score": score,
                "boundary_tie_size": tie_size,
                "boundary_slots": boundary_slots,
                "min_true_positives": minimum,
                "expected_true_positives": expected,
                "max_true_positives": maximum,
                "min_precision": minimum / top_k,
                "expected_precision": expected / top_k,
                "max_precision": maximum / top_k,
            }
        # AP credits each positive with precision after its entire tie group is included.
        if tied_positives:
            precision_terms.append(tied_positives * tp / (tp + fp))
        # Each positive outranks negatives below this score and ties negatives at this score.
        twice_concordant += tied_positives * (2 * (negatives - fp) + tied_negatives)
        if score >= threshold:
            fixed_tp, fixed_fp = tp, fp
        if include_sweep:
            sweep.append(_confusion(score, tp, fp, positives, negatives))

    result = {
        "average_precision": _ratio(math.fsum(precision_terms), positives),
        "auroc": _ratio(twice_concordant, 2 * positives * negatives),
        "at_threshold": _confusion(threshold, fixed_tp, fixed_fp, positives, negatives),
    }
    if include_sweep:
        result["sweep"] = sweep
    if boundary is not None:
        result["top_k"] = boundary
    return result


def _preview(identifiers: set[str]) -> str:
    shown = ", ".join(repr(identifier) for identifier in sorted(identifiers)[:5])
    return f"{len(identifiers)} ({shown}{', …' if len(identifiers) > 5 else ''})"


def _paired_bootstrap(
    labels: dict[str, int],
    methods: dict[str, dict[str, float]],
    results: list[dict],
    replicates: int,
    seed: int,
) -> dict:
    reference, *candidates = methods
    observed = {method["name"]: method["average_precision"] for method in results}
    reference_ap = observed[reference]
    differences = {name: [] for name in candidates}
    if reference_ap is not None:
        strata = [[], []]
        for identifier in sorted(labels):
            strata[labels[identifier]].append(identifier)
        rng = random.Random(seed)
        for _ in range(replicates):
            # Every method uses the same features, with replacement within each class.
            drawn = rng.choices(strata[0], k=len(strata[0])) + rng.choices(strata[1], k=len(strata[1]))
            aps = {}
            for name, scores in methods.items():
                rows = [(labels[identifier], scores[identifier]) for identifier in drawn]
                aps[name] = _ranking(rows, 0.0, include_sweep=False)["average_precision"]
            for name in candidates:
                differences[name].append(aps[name] - aps[reference])

    comparisons = []
    for name, samples in differences.items():
        interval = None
        if len(samples) == 1:
            interval = [samples[0], samples[0]]
        elif samples:
            cutoffs = quantiles(samples, n=40, method="inclusive")
            interval = [cutoffs[0], cutoffs[-1]]
        comparisons.append({
            "candidate_method": name,
            "delta": observed[name] - reference_ap if reference_ap is not None else None,
            "percentile_interval_95": interval,
        })
    return {
        "metric": "average_precision",
        "reference_method": reference,
        "replicates": replicates,
        "seed": seed,
        "stratified_by": "is_signal",
        "interpretation": (
            "Descriptive interval for candidate minus reference within this fixture, with fixed class counts."
        ),
        "comparisons": comparisons,
    }


def _score_methods(
    metadata: dict,
    labels: dict[str, int],
    methods: dict[str, dict[str, float]],
    groups: dict[str, list[str]],
    threshold: float,
    bootstrap_samples: int,
    seed: int,
    top_k: int | None,
) -> dict:
    threshold = _finite_number(threshold, "threshold")
    if type(bootstrap_samples) is not int or not 0 <= bootstrap_samples <= _MAX_BOOTSTRAP_SAMPLES:
        raise ValueError(f"bootstrap_samples must be an integer from 0 to {_MAX_BOOTSTRAP_SAMPLES}")
    if bootstrap_samples and len(methods) < 2:
        raise ValueError("paired bootstrap requires at least two methods")
    if type(seed) is not int:
        raise ValueError("seed must be an integer")
    if top_k is not None and (type(top_k) is not int or not 1 <= top_k <= len(labels)):
        raise ValueError(f"top_k must be an integer from 1 to {len(labels)}")
    positives = sum(labels.values())
    results = []
    for name, scores in methods.items():
        missing = labels.keys() - scores.keys()
        unexpected = scores.keys() - labels.keys()
        if missing or unexpected:
            problems = []
            if missing:
                problems.append(f"missing feature IDs {_preview(missing)}")
            if unexpected:
                problems.append(f"unexpected feature IDs {_preview(unexpected)}")
            raise ValueError(f"method {name!r}: {', '.join(problems)}")
        rows = [(label, scores[identifier]) for identifier, label in labels.items()]
        strata = []
        for group, identifiers in sorted(groups.items()):
            group_rows = [(labels[identifier], scores[identifier]) for identifier in identifiers]
            group_positives = sum(label for label, _ in group_rows)
            strata.append({
                "group": group,
                "feature_count": len(group_rows),
                "positive_count": group_positives,
                "negative_count": len(group_rows) - group_positives,
                **_ranking(group_rows, threshold, include_sweep=False),
            })
        results.append({
            "name": name,
            "coverage": {"matched": len(scores), "expected": len(labels)},
            **_ranking(rows, threshold, include_sweep=True, top_k=top_k),
            "groups": strata,
        })
    group_names = {identifier: group for group, identifiers in groups.items() for identifier in identifiers}
    truth_rows = [[identifier, labels[identifier], group_names.get(identifier, "All features")]
                  for identifier in sorted(labels)]
    canonical_truth = json.dumps(truth_rows, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    report = {
        "schema_version": 1,
        **metadata,
        "truth_fingerprint_sha256": hashlib.sha256(canonical_truth).hexdigest(),
        "feature_count": len(labels),
        "positive_count": positives,
        "negative_count": len(labels) - positives,
        "threshold": threshold,
        "methods": results,
    }
    if bootstrap_samples:
        report["paired_bootstrap"] = _paired_bootstrap(labels, methods, results, bootstrap_samples, seed)
    return report


def score_case(
    case: dict,
    *,
    threshold: float = 0.5,
    bootstrap_samples: int = 0,
    seed: int = 0,
    top_k: int | None = None,
) -> dict:
    """Score a JSON case, optionally reporting paired AP intervals and top-k tie bounds."""
    version = case.get("schema_version") if isinstance(case, dict) else None
    if type(version) is not int or version != 1:
        raise ValueError("case requires schema_version 1")
    metadata = {
        field: _text(case.get(field), f"case {field}")
        for field in ("id", "title", "description", "challenge")
    }
    provenance = case.get("provenance")
    if not isinstance(provenance, (dict, str)) or not provenance:
        raise ValueError("case provenance must be a non-empty object or string")
    try:
        json.dumps(provenance, allow_nan=False)
    except (TypeError, ValueError) as error:
        raise ValueError("case provenance must contain only finite JSON data") from error
    metadata["provenance"] = provenance

    features = case.get("features")
    if not isinstance(features, list) or not features:
        raise ValueError("case features must be a non-empty list")
    labels = {}
    groups = {}
    for index, feature in enumerate(features, 1):
        if not isinstance(feature, dict):
            raise ValueError(f"feature {index}: expected an object")
        identifier = _text(feature.get("feature_id"), f"feature {index}: feature_id")
        label = feature.get("is_signal")
        if type(label) is not int or label not in (0, 1):
            raise ValueError(f"feature {identifier!r}: is_signal must be 0 or 1")
        group = _text(feature.get("group"), f"feature {identifier!r}: group")
        _insert_unique(labels, identifier, label, "case")
        groups.setdefault(group, []).append(identifier)

    method_entries = case.get("methods")
    if not isinstance(method_entries, list) or not method_entries:
        raise ValueError("case methods must be a non-empty list")
    methods = {}
    for index, method in enumerate(method_entries, 1):
        if not isinstance(method, dict):
            raise ValueError(f"method {index}: expected an object")
        name = _text(method.get("name"), f"method {index}: name")
        if name in methods:
            raise ValueError(f"duplicate method name {name!r}")
        scores = method.get("scores")
        if not isinstance(scores, dict):
            raise ValueError(f"method {name!r}: scores must map feature IDs to numbers")
        methods[name] = {
            _text(identifier, f"method {name!r}: feature_id"): _finite_number(
                score, f"method {name!r}: score for {identifier!r}"
            )
            for identifier, score in scores.items()
        }
    return _score_methods(metadata, labels, methods, groups, threshold, bootstrap_samples, seed, top_k)


def load_csv_case(
    truth_path: str | Path,
    score_paths: Mapping[str, str | Path],
    *,
    groups_path: str | Path | None = None,
) -> dict:
    """Represent named local input tables in the shared case format."""
    if not score_paths:
        raise ValueError("at least one named score CSV is required")
    labels = _read_feature_column(truth_path, "is_signal")
    groups = _read_feature_column(groups_path, "group") if groups_path else {}
    if groups_path and groups.keys() != labels.keys():
        raise ValueError(
            f"groups CSV: missing feature IDs {_preview(labels.keys() - groups.keys())}; "
            f"unexpected feature IDs {_preview(groups.keys() - labels.keys())}"
        )
    return {
        "schema_version": 1,
        "id": "csv",
        "title": "CSV ranking benchmark",
        "description": "Exact feature alignment against the supplied binary truth labels.",
        "challenge": "Compare custom rankings against the same reference labels.",
        "provenance": {"kind": "user-provided-csv", "has_groups": groups_path is not None},
        "features": [
            {"feature_id": identifier, "is_signal": label, "group": groups.get(identifier, "All features")}
            for identifier, label in labels.items()
        ],
        "methods": [
            {"name": _text(name, "method name"), "scores": _read_feature_column(path, "score")}
            for name, path in score_paths.items()
        ],
    }


def score_csv(
    truth_path: str | Path,
    score_paths: Mapping[str, str | Path],
    *,
    groups_path: str | Path | None = None,
    threshold: float = 0.5,
    bootstrap_samples: int = 0,
    seed: int = 0,
    top_k: int | None = None,
) -> dict:
    """Score named CSV runs and optionally stratify them with a group CSV."""
    case = load_csv_case(truth_path, score_paths, groups_path=groups_path)
    report = score_case(case, threshold=threshold, bootstrap_samples=bootstrap_samples, seed=seed, top_k=top_k)
    if groups_path is None:
        for method in report["methods"]:
            method["groups"] = []
    return report
