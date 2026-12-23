"""Compare processed result tables against explicit reference values, offline."""

from __future__ import annotations

from collections import Counter, defaultdict, deque
from hashlib import sha256
import json
from math import isfinite, log2, sqrt
import re
from statistics import mean

from . import __version__
from .studio_cases import cases


HEADERS = {
    "taxonomy": ["read", "label"],
    "peaks": ["chrom", "start", "end"],
    "expression": ["feature", "value"],
    "mixture": ["sample", "component", "fraction"],
}
PRIMARY = {"taxonomy": "macro_f1", "peaks": "f1", "expression": "mae", "mixture": "mean_tv"}
MAX_ROWS = 100_000
MAX_PEAKS = 500


def _number(text, context):
    if not re.fullmatch(r"[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?", text):
        raise ValueError(f"{context}: expected a decimal number")
    value = float(text)
    if not isfinite(value) or not 0 <= value <= 1e100:
        raise ValueError(f"{context}: value outside [0, 1e100]")
    return value


def parse_table(family, text, *, prediction=False):
    """Parse strict, unquoted TSV. A header-only peak prediction means no calls."""
    lines = text.removeprefix("\ufeff").splitlines()
    header = HEADERS[family]
    if not lines or lines[0].split("\t") != header:
        raise ValueError("expected tab-separated columns " + ", ".join(header))
    limit = MAX_PEAKS if family == "peaks" else MAX_ROWS
    if len(lines) > limit + 1:
        raise ValueError(f"maximum {limit} rows per table")
    result, totals, keys = [], defaultdict(float), set()
    for i, line in enumerate(lines[1:], 2):
        row = line.split("\t")
        ctx = f"line {i}"
        if len(row) != len(header) or any(not v or v.strip() != v for v in row):
            raise ValueError(f"{ctx}: missing, extra or padded fields")
        if family == "peaks":
            if not all(re.fullmatch("[0-9]{1,12}", v) for v in row[1:]):
                raise ValueError(f"{ctx}: expected unsigned integer coordinates (up to 12 digits)")
            row[1:] = map(int, row[1:])
            if row[1] >= row[2]:
                raise ValueError(f"{ctx}: start must precede end")
            key = tuple(row)
        else:
            key = tuple(row[:-1])
            if family in {"expression", "mixture"}:
                row[-1] = _number(row[-1], ctx)
            if family == "mixture":
                if row[-1] > 1:
                    raise ValueError(f"{ctx}: fraction exceeds one")
                totals[row[0]] += row[-1]
        if key in keys:
            raise ValueError(f"{ctx}: duplicate key {key!r}")
        keys.add(key)
        result.append(row)
    if not result and not (family == "peaks" and prediction):
        raise ValueError("empty table")
    for sample, total in totals.items():
        if abs(total - 1) > 1e-8:
            raise ValueError(f"{sample}: fractions must sum to one")
    return sorted(result)


def table(family, rows):
    return "".join("\t".join(map(str, row)) + "\n" for row in [HEADERS[family], *rows])


def _taxonomy(truth, calls):
    gold, pred = Counter(v for _, v in truth), Counter(v for _, v in calls)
    correct = Counter()
    confusion = Counter()
    errors = []
    for (key, x), (_, y) in zip(truth, calls, strict=True):
        confusion[x, y] += 1
        if x == y:
            correct[x] += 1
        else:
            errors.append([key, x, y])
    labels = sorted(gold.keys() | pred.keys())
    by_label = [
        dict(label=k, expected=gold[k], called=pred[k], correct=correct[k],
             f1=2 * correct[k] / (gold[k] + pred[k]))
        for k in labels
    ]
    n = len(truth)
    metrics = dict(macro_f1=mean(r["f1"] for r in by_label), accuracy=sum(correct.values()) / n,
                   abundance_tv=sum(abs(gold[k] - pred[k]) for k in labels) / (2 * n),
                   unassigned=pred["?"] / n)
    return metrics, errors, dict(classes=by_label, confusion=[[x, y, c] for (x, y), c in sorted(confusion.items())])


def _peaks(truth, calls, cutoff):
    # Maximum-cardinality bipartite matching. A local best hit can strand a second call.
    edges = []
    for chrom, start, end in truth:
        neighbours = []
        for j, (name, a, b) in enumerate(calls):
            overlap = min(end, b) - max(start, a)
            if chrom == name and overlap > 0:
                reciprocal = overlap / max(end - start, b - a)
                if reciprocal >= cutoff:
                    neighbours.append((-reciprocal, j))
        edges.append([j for _, j in sorted(neighbours)])
    match, owner = {}, {}
    for root in range(len(truth)):
        queue = deque([root])
        previous = {}
        while queue:
            i = queue.popleft()
            for j in edges[i]:
                if j in previous:
                    continue
                previous[j] = i
                if j in owner:
                    queue.append(owner[j])
                    continue
                while j is not None:
                    i = previous[j]
                    old = match.get(i)
                    match[i], owner[j] = j, i
                    j = old
                queue.clear()
                break
    n = len(match)
    metrics = dict(f1=2*n/(len(truth)+len(calls)), precision=n/len(calls) if calls else 0,
                   recall=n/len(truth), matched=n, missed=len(truth)-n, extra=len(calls)-n)
    errors = [["missed", *v] for i, v in enumerate(truth) if i not in match]
    errors += [["extra", *v] for j, v in enumerate(calls) if j not in owner]
    return metrics, errors, dict(pairs=[[truth[i], calls[j]] for i, j in sorted(match.items())])


def _numeric(family, truth, calls):
    errors, residuals = [], []
    for x, y in zip(truth, calls, strict=True):
        residuals.append(y[-1] - x[-1])
        if x[-1] != y[-1]:
            errors.append([*x, y[-1], residuals[-1]])
    errors.sort(key=lambda row: -abs(row[-1]))
    metrics = dict(mae=mean(map(abs, residuals)), rmse=sqrt(mean(x*x for x in residuals)),
                   max_error=max(map(abs, residuals)))
    if family == "expression":
        metrics.update(bias=mean(residuals), log2_mae=mean(
            abs(log2(y[1]+1)-log2(x[1]+1)) for x, y in zip(truth, calls, strict=True)))
        return metrics, errors, {}
    by_sample = defaultdict(float)
    by_component = defaultdict(list)
    for (sample, component, _), delta in zip(truth, residuals, strict=True):
        by_sample[sample] += abs(delta)/2
        by_component[component].append(abs(delta))
    metrics.update(mean_tv=mean(by_sample.values()), worst_tv=max(by_sample.values()))
    return metrics, errors, dict(sample_tv=dict(by_sample),
                                 component_mae={k: mean(v) for k, v in by_component.items()})


def _digest(data):
    return sha256(json.dumps(data, separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def score(family, reference, predictions, *, cutoff=0.5):
    """Score two TSV strings with one-to-one alignment and explicit error records."""
    truth = parse_table(family, reference)
    calls = parse_table(family, predictions, prediction=True)
    if family != "peaks" and [x[:-1] for x in truth] != [x[:-1] for x in calls]:
        raise ValueError("prediction keys must exactly match reference keys")
    if family == "peaks":
        if not 0 < cutoff <= 1:
            raise ValueError("reciprocal overlap must be in (0, 1]")
        metrics, errors, details = _peaks(truth, calls, cutoff)
    elif family == "taxonomy":
        metrics, errors, details = _taxonomy(truth, calls)
    else:
        metrics, errors, details = _numeric(family, truth, calls)
    return dict(version=__version__, family=family, primary=PRIMARY[family],
                direction="higher" if family in {"peaks", "taxonomy"} else "lower",
                reference_sha256=_digest([family, truth]), predictions_sha256=_digest([family, calls]),
                cutoff=cutoff if family == "peaks" else None, rows=len(truth), metrics=metrics,
                errors=errors, details=details)


def compare(family, reference, a, b, *, cutoff=0.5):
    """A is the baseline. Positive improvement always favours B."""
    left, right = [score(family, reference, text, cutoff=cutoff) for text in (a, b)]
    key = left["primary"]
    diff = right["metrics"][key] - left["metrics"][key]
    improvement = diff if left["direction"] == "higher" else -diff
    return dict(primary=key, improvement=improvement, A=left, B=right)


def suite(family=None, *, cutoff=0.5):
    """Keep primary scores separate, since the four units are incomparable."""
    rows = []
    for case in cases():
        kind = case["family"]
        if family is not None and kind != family:
            continue
        result = compare(kind, *(table(kind, case[k]) for k in ("reference", "A", "B")), cutoff=cutoff)
        key = result["primary"]
        rows.append(dict(id=case["id"], family=kind, primary=key,
                         A=result["A"]["metrics"][key], B=result["B"]["metrics"][key],
                         improvement=result["improvement"]))
    return rows
