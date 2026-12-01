"""Generate the original synthetic cases used in Benchmark Lab."""

import argparse
import json
from itertools import cycle
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
CASES_DIR = ROOT / "src" / "omicsbench" / "benchmark_cases"
GENERATOR = "workflows/build_benchmark_lab_cases.py"
SCOPE = "Original abstract feature labels and scores for exploring binary evaluation."


def make_case(case_id, title, description, challenge, design, groups, methods):
    labelled_features = [(group, label) for group, labels in groups for label in labels]
    features = [
        {"feature_id": f"feature-{index:02d}", "is_signal": label, "group": group}
        for index, (group, label) in enumerate(labelled_features, start=1)
    ]
    return {
        "schema_version": 1,
        "id": case_id,
        "title": title,
        "description": description,
        "challenge": challenge,
        "provenance": {
            "kind": "deterministic-synthetic",
            "generator": GENERATOR,
            "design": design,
            "scope": SCOPE,
        },
        "features": features,
        "methods": [
            {
                "name": name,
                "scores": {
                    feature["feature_id"]: tick / 100
                    for feature, tick in zip(features, ticks, strict=True)
                },
            }
            for name, ticks in methods
        ],
    }


def class_imbalance():
    signal_scores = {4: 91, 17: 77, 28: 63, 41: 55, 58: 38}
    labels = [int(index in signal_scores) for index in range(64)]
    selective = [signal_scores.get(index, 6 + (11 * index) % 27) for index in range(64)]
    selective[34] = 95
    screen = [8 + (7 * index) % 29 for index in range(64)]
    for index in range(0, 64, 4):
        screen[index] = 90 + index % 7
    for index in signal_scores:
        screen[index] = 85 + index % 4
    return make_case(
        "class-imbalance",
        "High accuracy, missed signals",
        "Five of 64 features are signals. A constant low score can look strong when most features are background.",
        "At a 0.50 threshold, which method finds the most signals, and what happens to precision?",
        "Five fixed signal positions. A flat baseline, a selective ranking with one early false positive, and a broader screen.",
        [("all", labels)],
        [("Flat baseline", [8] * len(labels)), ("Selective ranking", selective), ("High-recall screen", screen)],
    )


def score_ties():
    labels = [
        1, 0, 0, 1,
        0, 1, 0, 1, 1, 0,
        0, 0, 1, 0, 0, 1, 0, 0,
        0, 0, 0, 1, 0, 0,
    ]
    coarse = [90] * 4 + [70] * 6 + [45] * 8 + [18] * 6
    offsets = [
        4, -3, 2, 1,
        3, 5, -2, 1, -1, 2,
        -3, 3, 5, -2, 0, 2, -1, 1,
        2, 3, 0, 5, -2, -3,
    ]
    resolved = [tick + offset for tick, offset in zip(coarse, offsets, strict=True)]
    return make_case(
        "score-ties",
        "A tie at the shortlist boundary",
        "The binned scorer assigns only four distinct scores. Its second band contains signals and background.",
        "When a tie crosses the cutoff at five features, how much can precision at five vary?",
        "Four fixed mixed-label score bands. Small fixed offsets preserve each band and resolve its internal score ties.",
        [("all", labels)],
        [("Binned scorer", coarse), ("Fine-grained scorer", resolved)],
    )


def calibration_drift():
    labels = [0, 1, 0, 1, 1, 0, 0, 1, 0, 1, 0, 0]
    scores = [12, 62, 25, 70, 58, 44, 17, 48, 34, 73, 27, 15]
    shifted = [tick + 22 for tick in scores]
    return make_case(
        "calibration-drift",
        "Same ranking, shifted scores",
        "Both batches have identical labels and within-batch ranks. One method adds 0.22 to every score in the shifted batch.",
        "Which measures stay fixed within the shifted batch, and which change at a score threshold of 0.50?",
        "A fixed label and score vector is repeated across two batches. The shifted method increases only the second batch's scores.",
        [("reference", labels), ("shifted", labels)],
        [("Stable scores", scores + scores), ("Shift-sensitive scores", scores + shifted)],
    )


def group_reversal():
    labels = [1, 0, 0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 0, 1]
    strong = [90, 21, 34, 85, 32, 62, 71, 48, 82, 29, 57, 76, 44, 66]
    weak = [59, 76, 43, 32, 61, 56, 81, 42, 45, 71, 52, 62, 35, 48]
    return make_case(
        "group-reversal",
        "Pooled tie, opposite group winners",
        "Both methods assign the same set of scores to each label when groups are pooled. Each ranks better in a different group.",
        "Can you choose the better method for each group using only the pooled ranking metrics?",
        "Two groups share a fixed label vector. The methods swap a strong ranking and an overlapping ranking across the groups.",
        [("group-a", labels), ("group-b", labels)],
        [("Scorer A", strong + weak), ("Scorer B", weak + strong)],
    )


def pooled_batch_confounding():
    high = [1, 1, 0, 1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0, 1]
    low = [0, 0, 1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0]
    groups = [("high-prevalence", high), ("low-prevalence", low)]
    feature_scores = []
    for _, labels in groups:
        background_ticks = cycle((54, 43, 31, 20))
        signal_ticks = cycle((78, 63, 57, 48))
        feature_scores.extend(next(signal_ticks if label else background_ticks) for label in labels)

    return make_case(
        "pooled-batch-confounding",
        "A batch shortcut looks good when pooled",
        "One batch contains 16 signals and the other contains four. The batch proxy gives every feature in a batch the same score.",
        "Does the batch proxy rank signals above background within either batch, even if its pooled ranking looks useful?",
        "Two equal-sized batches have different signal prevalence. The comparison scorer cycles through the same per-label score sets in both batches.",
        groups,
        [("Batch proxy", [82] * len(high) + [18] * len(low)), ("Feature scorer", feature_scores)],
    )


def top_k_tradeoff():
    labels = [1, 0, 0] * 10
    signals = [index for index, label in enumerate(labels) if label]
    background = [index for index, label in enumerate(labels) if not label]
    shortlist_order = signals[:5] + background + signals[5:]
    recovery_order = [
        signals[0], background[0], signals[1], background[1], *signals[2:], *background[2:]
    ]

    def scores_for_order(order):
        scores = [0] * len(order)
        for rank, index in enumerate(order):
            scores[index] = 98 - 3 * rank
        return scores

    return make_case(
        "top-k-tradeoff",
        "Shortlist precision versus recovery",
        "One method puts five signals at the very top but places the other five last. The second method brings all ten into its first 12 features.",
        "Which method wins at five reviewed features, and does the winner change when you compare average precision?",
        "Fixed label and ranking orders produce a reversal between precision at five and average precision across all 30 features.",
        [("all", labels)],
        [("Shortlist specialist", scores_for_order(shortlist_order)), ("Recovery specialist", scores_for_order(recovery_order))],
    )


def scores_by_label(labels, signal_scores, background_scores):
    signal = iter(signal_scores)
    background = iter(background_scores)
    return [next(signal if label else background) for label in labels]


def no_signal_group():
    mixed = [1, 0, 0, 1, 1, 0, 1, 0, 0, 1, 0, 0]
    background_only = [0] * 8
    mixed_scores = [82, 24, 17, 66, 71, 49, 60, 21, 39, 54, 36, 16]
    quiet = [18, 32, 21, 15, 28, 35, 12, 33]
    noisy = [19, 66, 21, 52, 28, 35, 12, 58]
    return make_case(
        "no-signal-group",
        "When recall has no denominator",
        "The background-only group contains eight features and zero signals. The two methods differ only in that group.",
        "Which rates are defined in the background-only group, and can you still compare its false positives?",
        "One fixed mixed group and one group of negatives. The noisy method raises three negative scores above 0.50.",
        [("mixed", mixed), ("background-only", background_only)],
        [("Quiet scorer", mixed_scores + quiet), ("Noisy scorer", mixed_scores + noisy)],
    )


def inverted_ranking():
    labels = [0, 1, 0, 1, 1, 1, 0, 1, 0, 0, 0, 1, 1, 0, 0, 1]
    direct = [20, 76, 31, 64, 41, 84, 28, 58, 49, 70, 13, 62, 42, 55, 37, 47]
    inverted = [100 - score for score in direct]
    return make_case(
        "inverted-ranking",
        "An upside-down ranking",
        "One series scores evidence for signal. The second is its exact complement and scores evidence for background.",
        "What happens to AUROC when you treat both series as scores where larger values indicate signal?",
        "The inverted score equals one minus the direct score on a mixed, tie-free score vector.",
        [("all", labels)],
        [("Signal orientation", direct), ("Background orientation", inverted)],
    )


def confident_outlier():
    labels = [1, 0] * 8 + [0, 0]
    outlier = scores_by_label(
        labels, [86, 83, 80, 77, 74, 71, 68, 65], [99, 48, 44, 40, 36, 32, 28, 24, 20, 16]
    )
    distributed = scores_by_label(
        labels, [95, 92, 89, 86, 83, 66, 62, 58], [79, 75, 71, 43, 39, 35, 31, 27, 23, 19]
    )
    return make_case(
        "confident-outlier",
        "One error above every signal",
        "One scorer places a single background feature first. The other places three background features ahead of three late signals.",
        "Which scorer wins on AUROC, and which wins on average precision when errors occur at different ranks?",
        "Fixed rankings place one error at rank one or distribute three errors after the five earliest signals.",
        [("all", labels)],
        [("Single outlier", outlier), ("Distributed errors", distributed)],
    )


def f1_switch():
    labels = [1, 0] * 8
    conservative = scores_by_label(
        labels, [95, 92, 87, 85, 46, 43, 41, 35], [78, 73, 63, 53, 32, 29, 22, 13]
    )
    moderate = scores_by_label(
        labels, [91, 78, 77, 76, 75, 74, 72, 65], [71, 70, 43, 37, 35, 28, 21, 16]
    )
    return make_case(
        "f1-switch",
        "The better F1 depends on the cutoff",
        "The conservative scorer gives high scores to four signals. The moderate scorer gives useful scores to all eight.",
        "Compare the two F1 scores at cutoffs 0.50 and 0.85. Does the preferred scorer change?",
        "Two fixed score vectors place different numbers of positives and false positives above two common thresholds.",
        [("all", labels)],
        [("Conservative scorer", conservative), ("Moderate scorer", moderate)],
    )


def small_group_blind_spot():
    large = [1, 0] * 28
    small = [1, 0] * 3
    large_signals = [75 + index % 13 for index in range(25)]
    large_background = [16 + (3 * index) % 20 for index in range(28)]
    small_background = [31, 26, 33]
    broad = scores_by_label(large, [46, 42, 44] + large_signals, large_background)
    broad += scores_by_label(small, [91, 80, 69], small_background)
    specialist = scores_by_label(large, [63, 59, 67] + large_signals, large_background)
    specialist += scores_by_label(small, [14, 18, 21], small_background)
    return make_case(
        "small-group-blind-spot",
        "The pooled result hides a missed group",
        "The small group contains only three of 31 signals. Both scorers recover 28 signals at 0.50, but they miss different features.",
        "Can two equal pooled recall values hide the contrast between finding every signal and finding none in the small group?",
        "A 56-feature group and a six-feature group have equal prevalence. Three missed signals move between groups at 0.50.",
        [("large-group", large), ("small-group", small)],
        [("Broad scorer", broad), ("Large-group specialist", specialist)],
    )


def score_scale_compression():
    labels = [0, 1, 0, 1, 1, 1, 0, 1, 0, 0, 0, 1, 0, 1]
    wide = [14, 96, 24, 84, 44, 72, 62, 58, 54, 48, 32, 26, 78, 92]
    compressed = [25 + score // 2 for score in wide]
    return make_case(
        "score-scale-compression",
        "Same ranking on two score scales",
        "The compressed scorer uses the transformation 0.25 + 0.5 × score across the whole case, so it preserves every rank.",
        "Compare the methods at 0.70, then try using 0.60 for the compressed scores. Which comparisons agree?",
        "An affine compression maps every even score tick to a unique new tick, translating a cutoff of 0.70 to 0.60.",
        [("all", labels)],
        [("Wide scale", wide), ("Compressed scale", compressed)],
    )


def threshold_equality():
    labels = [1, 0, 0, 1, 0, 1, 0, 1, 0, 1, 0, 0]
    boundary = [78, 66, 50, 50, 50, 50, 39, 73, 40, 44, 29, 19]
    staggered = [78, 66, 49, 51, 51, 49, 39, 73, 40, 44, 29, 19]
    return make_case(
        "threshold-equality",
        "Scores exactly on the cutoff",
        "Four features in the boundary scorer sit at exactly 0.50. Two are signals and two are background.",
        "Compare the confusion counts at 0.50 and 0.51. What does the change tell you about scores equal to the cutoff?",
        "Four fixed boundary scores are kept together by one method and distributed just above and below 0.50 by the other.",
        [("all", labels)],
        [("Boundary scores", boundary), ("Staggered scores", staggered)],
    )


def matched_ap_sensitivity():
    labels = [1, 0, 0, 0] * 5

    def ranked_scores(signal_ranks, selected):
        ticks = [96 - 5 * index for index in range(selected)]
        ticks += [48 - 2 * index for index in range(len(labels) - selected)]
        return scores_by_label(
            labels,
            [tick for rank, tick in enumerate(ticks, start=1) if rank in signal_ranks],
            [tick for rank, tick in enumerate(ticks, start=1) if rank not in signal_ranks],
        )

    return make_case(
        "matched-ap-sensitivity",
        "Equal average precision, different sensitivity",
        "The two tie-free rankings have exactly the same average precision. At 0.50 each produces one false positive.",
        "With equal average precision and the same false-positive count, do the methods also recover the same number of signals?",
        "Two explicit sets of five positive ranks have equal average precision and different recall at a matched false-positive budget.",
        [("all", labels)],
        [
            ("Four-signal cutoff", ranked_scores({2, 3, 4, 5, 20}, selected=5)),
            ("Two-signal cutoff", ranked_scores({1, 2, 10, 12, 15}, selected=3)),
        ],
    )


def background_hotspot():
    common = [1, 0, 0, 0, 0, 0] * 8
    edge = [1, 0, 0, 0, 1, 0, 0, 0]
    common_scores = [76 + index % 9 if label else 12 + (7 * index) % 25 for index, label in enumerate(common)]
    hotspot = common_scores.copy()
    hotspot[5] = 54
    hotspot += [80, 81, 72, 66, 74, 59, 35, 29]
    adjusted = common_scores.copy()
    adjusted[5], adjusted[11] = 53, 55
    adjusted += [76, 57, 45, 36, 71, 40, 32, 23]
    return make_case(
        "background-hotspot",
        "False positives concentrate in an edge group",
        "Only six of 46 background features belong to the edge group. The hotspot scorer produces four of its five false positives there at 0.50.",
        "How different are pooled specificity and edge-group specificity, and does the adjusted scorer give up any recall at 0.50?",
        "A small mixed group concentrates false positives while both methods keep all positive features above 0.50.",
        [("common-group", common), ("edge-group", edge)],
        [("Hotspot scorer", hotspot), ("Adjusted scorer", adjusted)],
    )


def build_cases():
    return [
        class_imbalance(),
        score_ties(),
        calibration_drift(),
        group_reversal(),
        pooled_batch_confounding(),
        top_k_tradeoff(),
        no_signal_group(),
        inverted_ranking(),
        confident_outlier(),
        f1_switch(),
        small_group_blind_spot(),
        score_scale_compression(),
        threshold_equality(),
        matched_ap_sensitivity(),
        background_hotspot(),
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Require checked-in files to match the generator.")
    args = parser.parse_args()
    cases = build_cases()
    expected = {
        CASES_DIR / f"{case['id']}.json": (json.dumps(case, indent=2, allow_nan=False) + "\n").encode("utf-8")
        for case in cases
    }
    if args.check:
        changed = [path for path, data in expected.items() if not path.is_file() or path.read_bytes() != data]
        unexpected = sorted(set(CASES_DIR.glob("*.json")) - expected.keys())
        for path in changed:
            print(f"Missing or different: {path.relative_to(ROOT).as_posix()}", file=sys.stderr)
        for path in unexpected:
            print(f"Unexpected: {path.relative_to(ROOT).as_posix()}", file=sys.stderr)
        if changed or unexpected:
            return 1
        print(f"Verified {len(expected)} deterministic benchmark cases.")
        return 0

    CASES_DIR.mkdir(parents=True, exist_ok=True)
    for path, data in expected.items():
        path.write_bytes(data)
    print(f"Wrote {len(expected)} deterministic benchmark cases.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
