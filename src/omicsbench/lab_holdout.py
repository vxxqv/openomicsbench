"""Choose cutoffs on tuning rows and apply them to a separate test partition."""

from __future__ import annotations

import random
from collections.abc import Mapping
from pathlib import Path

from .benchmark_lab import _confusion, _finite_number, _insert_unique, _read_feature_column, _text, score_case
from .lab_decisions import _feasible, choose_thresholds


def load_split(path: str | Path) -> dict[str, str]:
    """Read exact feature IDs and their assigned tuning or test split from CSV."""
    return _read_feature_column(path, "split")


def _counts(features: list[dict]) -> dict[str, int]:
    positives = sum(feature["is_signal"] for feature in features)
    return {"feature_count": len(features), "positive_count": positives, "negative_count": len(features) - positives}


def _features(case: dict) -> dict[str, dict]:
    entries = case.get("features") if isinstance(case, dict) else None
    if not isinstance(entries, list) or not entries:
        raise ValueError("case features must be a non-empty list")
    features = {}
    for index, entry in enumerate(entries, 1):
        if not isinstance(entry, dict):
            raise ValueError(f"feature {index}: expected an object")
        identifier = _text(entry.get("feature_id"), f"feature {index}: feature_id")
        label = entry.get("is_signal")
        if type(label) is not int or label not in (0, 1):
            raise ValueError(f"feature {identifier!r}: is_signal must be 0 or 1")
        _text(entry.get("group"), f"feature {identifier!r}: group")
        _insert_unique(features, identifier, entry, "case")
    return features


def _partition(
    features: dict[str, dict], split: Mapping[str, str] | None, test_fraction: float | None, seed: int | None
) -> tuple[dict[str, str], dict]:
    if split is not None:
        if test_fraction is not None or seed is not None:
            raise ValueError("An explicit split cannot be combined with test_fraction or seed.")
        if not isinstance(split, Mapping):
            raise ValueError("split must map feature IDs to tune or test")
        missing = features.keys() - split.keys()
        unexpected = split.keys() - features.keys()
        if missing or unexpected:
            raise ValueError(
                f"split feature IDs must match truth exactly ({len(missing)} missing, {len(unexpected)} unexpected)"
            )
        for identifier, stage in split.items():
            if stage not in ("tune", "test"):
                raise ValueError(f"split for feature {identifier!r} must be tune or test")
        return dict(split), {"method": "provided", "seed": None, "requested_test_fraction": None}

    fraction = 0.30 if test_fraction is None else _finite_number(test_fraction, "test_fraction")
    if not 0 < fraction < 1:
        raise ValueError("test_fraction must be strictly between 0 and 1")
    seed = 0 if seed is None else seed
    if type(seed) is not int:
        raise ValueError("seed must be an integer")
    rng = random.Random(seed)
    strata: list[list[str]] = [[], []]
    for identifier, feature in sorted(features.items()):
        strata[feature["is_signal"]].append(identifier)
    test_ids: set[str] = set()
    for stratum in strata:
        if len(stratum) < 2:
            raise ValueError("Holdout requires at least two features of each class.")
        count = max(1, min(len(stratum) - 1, int(len(stratum) * fraction + 0.5)))
        test_ids.update(rng.sample(stratum, count))
    assignments = {identifier: "test" if identifier in test_ids else "tune" for identifier in features}
    return assignments, {"method": "label_stratified", "seed": seed, "requested_test_fraction": fraction}


def _score_sets(case: dict, tune_ids: list[str], test_ids: list[str]) -> tuple[list[dict], list[dict]]:
    methods = case.get("methods")
    if not isinstance(methods, list) or not methods:
        raise ValueError("case methods must be a non-empty list")
    known_ids = set(tune_ids).union(test_ids)
    tune = []
    test = []
    for index, entry in enumerate(methods, 1):
        if not isinstance(entry, dict):
            raise ValueError(f"method {index}: expected an object")
        name = _text(entry.get("name"), f"method {index}: name")
        scores = entry.get("scores")
        if not isinstance(scores, dict):
            raise ValueError(f"method {name!r}: scores must map feature IDs to numbers")
        missing = known_ids - scores.keys()
        unexpected = scores.keys() - known_ids
        if missing or unexpected:
            raise ValueError(
                f"method {name!r}: feature IDs must match truth exactly "
                f"({len(missing)} missing, {len(unexpected)} unexpected)"
            )
        tune.append({"name": name, "scores": {identifier: scores[identifier] for identifier in tune_ids}})
        test.append({"name": name, "scores": {identifier: scores[identifier] for identifier in test_ids}})
    return tune, test


def _apply_threshold(features: list[dict], scores: dict[str, float], selected: dict | None) -> dict:
    counts = _counts(features)
    metrics = None
    if selected is not None:
        threshold = selected["threshold"]
        labels_called = [
            feature["is_signal"] for feature in features
            if threshold is not None and scores[feature["feature_id"]] >= threshold
        ]
        tp = sum(labels_called)
        metrics = _confusion(threshold, tp, len(labels_called) - tp, counts["positive_count"], counts["negative_count"])
    return {**counts, "at_threshold": metrics}


def evaluate_holdout(
    case: dict,
    *,
    split: Mapping[str, str] | None = None,
    test_fraction: float | None = None,
    seed: int | None = None,
    min_precision: float | None = None,
    min_recall: float | None = None,
    max_false_positives: int | None = None,
    prefer: str = "f1",
) -> dict:
    """Choose one cutoff per method on tune rows, then evaluate that cutoff on test rows.

    Automatic splits stratify by label, round each test class count to the
    nearest integer with half rounded up, then keep at least one row from each
    class in both stages. Provide a split when rows share independent units.
    """
    features = _features(case)
    assignments, receipt = _partition(features, split, test_fraction, seed)
    stage_features = {
        stage: [features[identifier] for identifier in sorted(features) if assignments[identifier] == stage]
        for stage in ("tune", "test")
    }
    for stage, entries in stage_features.items():
        counts = _counts(entries)
        if not counts["positive_count"] or not counts["negative_count"]:
            raise ValueError(f"{stage} split must contain both positive and negative labels")
        receipt[stage] = {**counts, "feature_ids": [entry["feature_id"] for entry in entries]}
    receipt["actual_test_fraction"] = len(stage_features["test"]) / len(features)

    tune_methods, test_methods = _score_sets(case, receipt["tune"]["feature_ids"], receipt["test"]["feature_ids"])
    tune_scores = score_case({**case, "features": stage_features["tune"], "methods": tune_methods})
    decision = choose_thresholds(
        tune_scores, min_precision=min_precision, min_recall=min_recall,
        max_false_positives=max_false_positives, prefer=prefer,
    )

    test_features = stage_features["test"]
    groups: dict[str, list[dict]] = {}
    if not isinstance(case["provenance"], dict) or case["provenance"].get("has_groups") is not False:
        for feature in test_features:
            groups.setdefault(feature["group"], []).append(feature)
    tune_groups = {feature["group"] for feature in stage_features["tune"]}
    receipt["shared_groups"] = sorted(tune_groups & groups.keys())
    tune_counts = _counts(stage_features["tune"])
    results = []
    for chosen, method in zip(decision["methods"], test_methods, strict=True):
        name = chosen["name"]
        scores = {
            identifier: _finite_number(value, f"method {name!r}: score for {identifier!r}")
            for identifier, value in method["scores"].items()
        }
        selected = chosen["selected"]
        test = _apply_threshold(test_features, scores, selected)
        metrics = test["at_threshold"]
        test_status = "not_evaluated"
        if metrics is not None:
            test_status = "evaluated" if metrics["tp"] + metrics["fp"] else "no_calls"
        results.append({
            "name": name,
            "status": chosen["status"],
            "threshold": selected["threshold"] if selected is not None else None,
            "tune": {**tune_counts, "at_threshold": selected},
            "test": {
                **test,
                "status": test_status,
                "groups": [
                    {"group": group, **_apply_threshold(entries, scores, selected)}
                    for group, entries in sorted(groups.items())
                ],
                "meets_tune_constraints": _feasible(metrics, decision["constraints"]) if metrics is not None else None,
            },
        })

    return {
        "schema_version": 1,
        "id": tune_scores["id"],
        "title": tune_scores["title"],
        "operation": "holdout",
        "split": receipt,
        "constraints": decision["constraints"],
        "prefer": decision["prefer"],
        "interpretation": (
            "Cutoffs are frozen before applying them to the test partition. "
            "Cutoffs use the original score scale. "
            "Choose independent test rows by donor, batch, or time when rows are related. "
            "Keep test rows separate from upstream model fitting and calibration. "
            "Editing constraints or scores after inspecting results consumes this holdout. "
            "Test constraints use the same absolute false-positive budget when specified."
        ),
        "methods": results,
    }
