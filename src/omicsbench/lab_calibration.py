"""Describe reliability of probability forecasts on labeled benchmark fixtures."""

from __future__ import annotations

from bisect import bisect_right
from math import fsum, log, log1p

from .benchmark_lab import _finite_number, _insert_unique, _text


def _summarize(rows: list[tuple[int, float]], edges: list[float]) -> dict:
    internal_edges = edges[1:-1]
    buckets: list[list[tuple[int, float]]] = [[] for _ in edges[:-1]]
    losses = []
    impossible = 0
    for label, probability in rows:
        buckets[bisect_right(internal_edges, probability)].append((label, probability))
        if label == 1 and probability > 0:
            losses.append(-log(probability))
        elif label == 0 and probability < 1:
            losses.append(-log1p(-probability))
        else:
            impossible += 1

    bins = []
    calibration_terms = []
    for index, bucket in enumerate(buckets):
        count = len(bucket)
        events = sum(label for label, _ in bucket)
        bin_probability = bin_rate = None
        if count:
            bin_probability = fsum(probability for _, probability in bucket) / count
            bin_rate = events / count
            calibration_terms.append(count * abs(bin_rate - bin_probability))
        bins.append({
            "lower": edges[index],
            "upper": edges[index + 1],
            "count": count,
            "event_count": events,
            "observed_rate": bin_rate,
            "mean_probability": bin_probability,
        })

    n = len(rows)
    events = sum(label for label, _ in rows)
    observed_rate = events / n
    brier = fsum((probability - label) ** 2 for label, probability in rows) / n
    reference = observed_rate * (1 - observed_rate)
    return {
        "feature_count": n,
        "event_count": events,
        "observed_rate": observed_rate,
        "mean_probability": fsum(probability for _, probability in rows) / n,
        "brier_score": brier,
        "brier_reference": reference,
        "brier_skill": 1 - brier / reference if reference else None,
        "ece": fsum(calibration_terms) / n,
        "log_loss": None if impossible else fsum(losses) / n,
        "impossible_outcomes": impossible,
        "bins": bins,
    }


def calibrate_case(case: dict, *, bins: int = 10) -> dict:
    """Summarize fixture reliability when every method score is a probability.

    Equal-width bins include their lower edge. Only the last bin also includes
    its upper edge. The reference is the empirical prevalence for each summary.
    Log loss is undefined as a finite number when a forecast assigns zero
    probability to any observed outcome.
    """
    if type(bins) is not int or not 1 <= bins <= 100:
        raise ValueError("bins must be an integer from 1 to 100")
    version = case.get("schema_version") if isinstance(case, dict) else None
    if type(version) is not int or version != 1:
        raise ValueError("case requires schema_version 1")
    identifier = _text(case.get("id"), "case id")
    title = _text(case.get("title"), "case title")
    features = case.get("features")
    if not isinstance(features, list) or not features:
        raise ValueError("case features must be a non-empty list")
    labels: dict[str, int] = {}
    groups: dict[str, list[str]] = {}
    for index, feature in enumerate(features, 1):
        if not isinstance(feature, dict):
            raise ValueError(f"feature {index}: expected an object")
        feature_id = _text(feature.get("feature_id"), f"feature {index}: feature_id")
        label = feature.get("is_signal")
        if type(label) is not int or label not in (0, 1):
            raise ValueError(f"feature {feature_id!r}: is_signal must be 0 or 1")
        group = _text(feature.get("group"), f"feature {feature_id!r}: group")
        _insert_unique(labels, feature_id, label, "case")
        groups.setdefault(group, []).append(feature_id)

    methods = case.get("methods")
    if not isinstance(methods, list) or not methods:
        raise ValueError("case methods must be a non-empty list")
    edges = [index / bins for index in range(bins + 1)]
    results = []
    names = set()
    for index, method in enumerate(methods, 1):
        if not isinstance(method, dict):
            raise ValueError(f"method {index}: expected an object")
        name = _text(method.get("name"), f"method {index}: name")
        if name in names:
            raise ValueError(f"duplicate method name {name!r}")
        names.add(name)
        scores = method.get("scores")
        if not isinstance(scores, dict):
            raise ValueError(f"method {name!r}: scores must map feature IDs to probabilities")
        missing = labels.keys() - scores.keys()
        unexpected = scores.keys() - labels.keys()
        if missing or unexpected:
            raise ValueError(
                f"method {name!r}: feature IDs must match truth exactly "
                f"({len(missing)} missing, {len(unexpected)} unexpected)"
            )
        rows = {}
        for feature_id, label in labels.items():
            field = f"method {name!r}: probability for {feature_id!r}"
            probability = _finite_number(scores[feature_id], field)
            if not 0 <= probability <= 1:
                raise ValueError(f"{field} must be in [0, 1]")
            rows[feature_id] = (label, probability)
        results.append({
            "name": name,
            **_summarize(list(rows.values()), edges),
            "groups": [
                {"group": group, **_summarize([rows[feature_id] for feature_id in feature_ids], edges)}
                for group, feature_ids in sorted(groups.items())
            ],
        })

    return {
        "schema_version": 1,
        "id": identifier,
        "title": title,
        "feature_count": len(labels),
        "bin_count": bins,
        "interpretation": (
            "Descriptive reliability within this labeled fixture. "
            "Treat scores as probabilities only where their source supports that interpretation."
        ),
        "methods": results,
    }
