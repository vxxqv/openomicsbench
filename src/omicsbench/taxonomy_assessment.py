"""Compare abundance tables at ranks explicitly represented in the inputs."""

from __future__ import annotations

import csv
import gzip
import math
from pathlib import Path


RANKS = ("domain", "kingdom", "phylum", "class", "order", "family", "genus", "species")
_RANK_ALIASES = dict(zip("dkpcofgs", RANKS)) | {"superkingdom": "domain"}
_TABLE_COLUMNS = {
    "tsv": ("rank", "taxon_id", "abundance"),
    "bracken": ("taxonomy_lvl", "taxonomy_id", "new_est_reads"),
}
_UNCLASSIFIED = "0"


def _canonical_rank(rank: str, source: str) -> str:
    value = rank.strip().lower()
    canonical = _RANK_ALIASES.get(value, value)
    if canonical not in RANKS:
        raise ValueError(f"{source}: unsupported rank {rank!r}. Use one of: {', '.join(RANKS)}")
    return canonical


def _read_table(path: Path, table_format: str) -> dict[str, dict[str, float]]:
    rank_column, id_column, weight_column = _TABLE_COLUMNS[table_format]
    required = set(_TABLE_COLUMNS[table_format])
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    ranks: dict[str, dict[str, float]] = {}
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t", strict=True)
        try:
            header = rows.fieldnames or []
            if len(header) != len(set(header)) or not required.issubset(header):
                raise ValueError(f"{path}: expected a unique TSV header with {', '.join(sorted(required))}")
            for row in rows:
                source = f"{path}:{rows.line_num}"
                if None in row or None in row.values():
                    raise ValueError(f"{source}: row length differs from the header")
                rank = _canonical_rank(row[rank_column], source)
                taxon_id = row[id_column].strip()
                if not taxon_id or any(character.isspace() for character in taxon_id):
                    raise ValueError(f"{source}: expected a nonempty identifier without whitespace")
                if taxon_id.lower() == "unclassified":
                    taxon_id = _UNCLASSIFIED
                try:
                    weight = float(row[weight_column])
                except ValueError as exc:
                    raise ValueError(f"{source}: {weight_column} must be a finite, nonnegative number") from exc
                if not math.isfinite(weight) or weight < 0:
                    raise ValueError(f"{source}: {weight_column} must be a finite, nonnegative number")
                weights = ranks.setdefault(rank, {})
                if taxon_id in weights:
                    raise ValueError(f"{source}: duplicate identifier {taxon_id!r} at rank {rank!r}")
                weights[taxon_id] = weight
        except csv.Error as exc:
            raise ValueError(f"{path}:{rows.line_num}: {exc}") from exc
    if not ranks:
        raise ValueError(f"{path}: no abundance rows found")
    return ranks


def _proportions(weights: dict[str, float]) -> dict[str, float]:
    scale = max(weights.values(), default=0.0)
    if scale == 0.0:
        return {}
    # Scaling first keeps the sum finite even when individual weights are large.
    scaled = {identifier: weight / scale for identifier, weight in weights.items()}
    total = math.fsum(scaled.values())
    return {identifier: weight / total for identifier, weight in scaled.items()}


def _unclassified_fraction(weights: dict[str, float]) -> float | None:
    if _UNCLASSIFIED not in weights:
        return None
    return _proportions(weights).get(_UNCLASSIFIED)


def _composition(reference: dict[str, float], prediction: dict[str, float], detail_limit: int) -> dict | None:
    if not reference or not prediction:
        return None
    expected = _proportions(reference)
    observed = _proportions(prediction)
    differences = []
    for identifier in expected.keys() | observed.keys():
        baseline = expected.get(identifier, 0.0)
        estimate = observed.get(identifier, 0.0)
        if estimate != baseline:
            differences.append({
                "taxon_id": identifier,
                "reference_fraction": baseline,
                "prediction_fraction": estimate,
                "difference": estimate - baseline,
            })
    l1 = min(2.0, math.fsum(abs(row["difference"]) for row in differences))
    differences.sort(key=lambda row: (-abs(row["difference"]), row["taxon_id"]))
    return {"l1_distance": l1, "bray_curtis": l1 / 2, "largest_differences": differences[:detail_limit]}


def _assess_rank(reference: dict[str, float], prediction: dict[str, float], detail_limit: int) -> dict:
    expected = {identifier: weight for identifier, weight in reference.items() if identifier != _UNCLASSIFIED and weight > 0}
    observed = {identifier: weight for identifier, weight in prediction.items() if identifier != _UNCLASSIFIED and weight > 0}
    tp = len(expected.keys() & observed.keys())
    fp = len(observed) - tp
    fn = len(expected) - tp
    return {
        "presence": {
            "true_positives": tp,
            "false_positives": fp,
            "false_negatives": fn,
            "precision": tp / len(observed) if observed else None,
            "recall": tp / len(expected) if expected else None,
            "f1": 2 * tp / (len(expected) + len(observed)) if expected or observed else None,
        },
        "unclassified_fraction": {
            "reference": _unclassified_fraction(reference),
            "prediction": _unclassified_fraction(prediction),
        },
        "composition": _composition(expected, observed, detail_limit),
    }


def assess_abundance(
    reference: Path,
    prediction: Path,
    *,
    prediction_format: str = "tsv",
    ranks: tuple[str, ...] = (),
    detail_limit: int = 20,
) -> dict:
    """Score matching identifiers and relative abundance separately per rank."""
    if prediction_format not in _TABLE_COLUMNS:
        raise ValueError(f"unknown prediction format: {prediction_format!r}")
    if detail_limit < 0:
        raise ValueError("detail limit must be nonnegative")
    expected = _read_table(Path(reference), "tsv")
    observed = _read_table(Path(prediction), prediction_format)
    requested = {_canonical_rank(rank, "requested rank") for rank in ranks} if ranks else set(expected)
    for side, table in (("reference", expected), ("prediction", observed)):
        missing = requested - table.keys()
        if missing:
            raise ValueError(f"{side} is missing requested ranks: {', '.join(sorted(missing))}")
    return {
        "operation": "taxon_assess",
        "reference": str(reference),
        "prediction": str(prediction),
        "prediction_format": prediction_format,
        "ranks": {
            rank: _assess_rank(expected[rank], observed[rank], detail_limit)
            for rank in RANKS
            if rank in requested
        },
    }
