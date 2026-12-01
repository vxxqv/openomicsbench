import copy
import json
import tempfile
import unittest
from pathlib import Path

from omicsbench.benchmark_lab import score_case, score_csv
from omicsbench.lab_decisions import choose_thresholds


def scoring_report(labels, scores):
    identifiers = [f"feature-{index}" for index in range(len(labels))]
    return score_case({
        "schema_version": 1,
        "id": "test-thresholds",
        "title": "Threshold selection",
        "description": "Synthetic signal and background features.",
        "challenge": "Choose an operating threshold.",
        "provenance": {"kind": "synthetic"},
        "features": [
            {"feature_id": identifier, "is_signal": label, "group": "all"}
            for identifier, label in zip(identifiers, labels, strict=True)
        ],
        "methods": [{"name": "scores", "scores": dict(zip(identifiers, scores, strict=True))}],
    })


class LabDecisionTests(unittest.TestCase):
    def test_frontier_retains_incomparable_points_and_explicit_endpoints(self):
        report = scoring_report([0, 1, 1, 0, 1, 0, 0], [0.92, 0.91, 0.86, 0.80, 0.78, 0.72, 0.68])
        result = choose_thresholds(report, max_false_positives=1)
        method, = result["methods"]
        self.assertEqual(result["id"], "test-thresholds")
        self.assertEqual((method["threshold_count"], method["feasible_count"]), (8, 4))
        self.assertEqual(
            [(point["threshold"], point["tp"], point["fp"], point["feasible"]) for point in method["frontier"]],
            [(None, 0, 0, True), (0.86, 2, 1, True), (0.78, 3, 2, False)],
        )
        self.assertEqual(method["endpoints"]["no_calls"]["threshold"], None)
        self.assertEqual(method["endpoints"]["all_calls"]["threshold"], 0.68)
        self.assertEqual((method["endpoints"]["all_calls"]["tp"], method["endpoints"]["all_calls"]["fp"]), (3, 4))
        self.assertEqual((method["selected"]["threshold"], method["status"]), (0.86, "selected"))

    def test_impossible_constraints_keep_the_frontier_without_a_selection(self):
        report = scoring_report([0, 1, 0, 1], [0.9, 0.8, 0.7, 0.6])
        method, = choose_thresholds(report, min_precision=0.8, min_recall=1)["methods"]
        self.assertEqual(method["status"], "unattainable")
        self.assertEqual(method["feasible_count"], 0)
        self.assertIsNone(method["selected"])
        self.assertTrue(method["frontier"])
        self.assertFalse(any(point["feasible"] for point in method["frontier"]))

    def test_no_call_selection_cannot_split_a_mixed_tie(self):
        report = scoring_report([1, 0, 1, 0], [0.9, 0.9, 0.8, 0.7])
        method, = choose_thresholds(report, max_false_positives=0, min_recall=0)["methods"]
        self.assertEqual((method["status"], method["threshold_count"], method["feasible_count"]), ("no_calls", 4, 1))
        self.assertIsNone(method["selected"]["threshold"])
        self.assertIsNone(method["selected"]["precision"])
        self.assertEqual(method["selected"]["recall"], 0)
        impossible, = choose_thresholds(report, max_false_positives=0, min_precision=0)["methods"]
        self.assertEqual(impossible["status"], "unattainable")

    def test_no_signal_no_calls_beats_false_only_calls_with_zero_f1(self):
        report = scoring_report([0, 0], [0.9, 0.1])
        method, = choose_thresholds(report)["methods"]
        self.assertEqual(method["status"], "no_calls")
        self.assertIsNone(method["selected"]["f1"])
        impossible, = choose_thresholds(report, min_recall=0)["methods"]
        self.assertEqual(impossible["status"], "unattainable")
        defined_precision, = choose_thresholds(report, min_precision=0)["methods"]
        self.assertEqual(defined_precision["selected"]["fp"], 1)
        self.assertEqual(defined_precision["selected"]["precision"], 0)

    def test_preferences_break_ties_with_more_tp_then_fewer_fp(self):
        report = scoring_report([1, 0, 0, 1, 0], [0.9, 0.8, 0.7, 0.6, 0.5])
        f1, = choose_thresholds(report)["methods"]
        precision, = choose_thresholds(report, prefer="precision")["methods"]
        recall, = choose_thresholds(report, prefer="recall")["methods"]
        self.assertEqual((f1["selected"]["threshold"], f1["selected"]["tp"]), (0.6, 2))
        self.assertEqual((precision["selected"]["threshold"], precision["selected"]["tp"]), (0.9, 1))
        self.assertEqual((recall["selected"]["threshold"], recall["selected"]["fp"]), (0.6, 2))
        self.assertEqual(f1["selected"]["f1"], precision["selected"]["f1"])

    def test_multiple_methods_are_independent_and_results_do_not_mutate_report(self):
        report = scoring_report([1, 0], [0.9, 0.1])
        reversed_method, = scoring_report([1, 0], [0.1, 0.9])["methods"]
        report["methods"].append({**reversed_method, "name": "reversed"})
        original = copy.deepcopy(report)
        decision = choose_thresholds(report, min_precision=1)
        selected, unattainable = decision["methods"]
        self.assertEqual((selected["name"], selected["status"]), ("scores", "selected"))
        self.assertEqual((unattainable["name"], unattainable["status"]), ("reversed", "unattainable"))
        json.dumps(decision, allow_nan=False)
        selected["selected"]["tp"] = 0
        selected["endpoints"]["all_calls"]["threshold"] = None
        self.assertEqual(report, original)

    def test_looks_at_real_csv_scores_including_negative_thresholds(self):
        with tempfile.TemporaryDirectory() as directory:
            truth, scores = Path(directory) / "truth.csv", Path(directory) / "scores.csv"
            truth.write_text("feature_id,is_signal\nA,1\nB,0\n", encoding="utf-8")
            scores.write_text("feature_id,score\nA,-1.3\nB,-8\n", encoding="utf-8")
            report = score_csv(truth, {"scores": scores})
        method, = choose_thresholds(report, min_precision=0.95, min_recall=1)["methods"]
        self.assertEqual((method["selected"]["threshold"], method["status"]), (-1.3, "selected"))

    def test_rejects_invalid_policy_and_incomplete_or_inconsistent_sweeps(self):
        report = scoring_report([1, 0], [0.9, 0.1])
        for policy in (
            {"min_precision": True}, {"min_precision": float("nan")}, {"min_recall": 1.1},
            {"max_false_positives": 0.2}, {"max_false_positives": -1}, {"prefer": "auroc"},
        ):
            with self.subTest(policy=policy), self.assertRaises(ValueError):
                choose_thresholds(report, **policy)
        incomplete = copy.deepcopy(report)
        incomplete["methods"][0]["sweep"].pop()
        with self.assertRaisesRegex(ValueError, "must end with the all-calls point"):
            choose_thresholds(incomplete)
        inconsistent = copy.deepcopy(report)
        inconsistent["methods"][0]["sweep"][1]["precision"] = 0.2
        with self.assertRaisesRegex(ValueError, "inconsistent confusion counts or rates"):
            choose_thresholds(inconsistent)


if __name__ == "__main__":
    unittest.main()
