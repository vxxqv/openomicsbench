import json
import tempfile
import unittest
from pathlib import Path

from omicsbench.benchmark_lab import load_case, score_case, score_csv


def sample_case():
    return {
        "schema_version": 1,
        "id": "small-tie",
        "title": "Four features with a tie",
        "description": "Two positive labels and two negative labels.",
        "challenge": "The top positive and negative are tied.",
        "provenance": {"kind": "synthetic"},
        "features": [
            {"feature_id": "A", "is_signal": 1, "group": "mixed"},
            {"feature_id": "B", "is_signal": 0, "group": "mixed"},
            {"feature_id": "C", "is_signal": 1, "group": "signal-only"},
            {"feature_id": "D", "is_signal": 0, "group": "background-only"},
        ],
        "methods": [{"name": "original", "scores": {"A": 2, "B": 2, "C": 1, "D": -1}}],
    }


class BenchmarkCaseTests(unittest.TestCase):
    def test_hand_calculated_ranking_and_tie_sweep(self):
        case = sample_case()
        report = score_case(case, threshold=2)
        self.assertEqual(report["id"], case["id"])
        self.assertEqual(report["provenance"], case["provenance"])
        self.assertEqual((report["feature_count"], report["positive_count"], report["negative_count"]), (4, 2, 2))
        method = report["methods"][0]
        self.assertEqual(method["coverage"], {"matched": 4, "expected": 4})
        # Each positive contributes half the recall. Precision at their tie buckets is 1/2 and 2/3.
        self.assertAlmostEqual(method["average_precision"], 7 / 12)
        # Two of four positive-negative pairs are ordered correctly and one is tied.
        self.assertEqual(method["auroc"], 5 / 8)
        self.assertEqual([point["threshold"] for point in method["sweep"]], [None, 2, 1, -1])
        self.assertEqual(method["sweep"][0], {
            "threshold": None, "tp": 0, "fp": 0, "tn": 2, "fn": 2,
            "precision": None, "recall": 0, "specificity": 1, "f1": 0,
        })
        self.assertEqual(method["at_threshold"], method["sweep"][1])
        self.assertEqual(method["at_threshold"], {
            "threshold": 2, "tp": 1, "fp": 1, "tn": 1, "fn": 1,
            "precision": 0.5, "recall": 0.5, "specificity": 0.5, "f1": 0.5,
        })
        self.assertEqual(method["sweep"][-1]["precision"], 0.5)
        self.assertEqual(method["sweep"][-1]["recall"], 1)

    def test_monotone_score_changes_keep_ranks_and_shift_fixed_cutoff(self):
        case = sample_case()
        scores = case["methods"][0]["scores"]
        case["methods"].append({"name": "shifted", "scores": {key: value + 100 for key, value in scores.items()}})
        original, shifted = score_case(case, threshold=2)["methods"]
        self.assertEqual((original["name"], shifted["name"]), ("original", "shifted"))
        self.assertEqual(original["auroc"], shifted["auroc"])
        self.assertEqual(original["average_precision"], shifted["average_precision"])
        self.assertEqual(shifted["at_threshold"]["recall"], 1)
        self.assertEqual(shifted["at_threshold"]["specificity"], 0)

    def test_order_within_ties_does_not_change_metrics(self):
        case = sample_case()
        original = score_case(case)
        case["features"].reverse()
        case["methods"][0]["scores"] = dict(reversed(list(case["methods"][0]["scores"].items())))
        self.assertEqual(score_case(case), original)

    def test_groups_with_absent_classes_use_json_null_for_undefined_rates(self):
        groups = {group["group"]: group for group in score_case(sample_case(), threshold=2)["methods"][0]["groups"]}
        self.assertEqual(groups["mixed"]["average_precision"], 0.5)
        self.assertEqual(groups["mixed"]["auroc"], 0.5)
        self.assertEqual(groups["signal-only"]["average_precision"], 1)
        self.assertIsNone(groups["signal-only"]["auroc"])
        self.assertIsNone(groups["signal-only"]["at_threshold"]["specificity"])
        self.assertIsNone(groups["background-only"]["average_precision"])
        self.assertIsNone(groups["background-only"]["auroc"])
        self.assertIsNone(groups["background-only"]["at_threshold"]["f1"])
        self.assertIn('"auroc": null', json.dumps(groups, allow_nan=False))

    def test_rejects_duplicate_labels_methods_and_json_keys(self):
        case = sample_case()
        case["features"].append(dict(case["features"][0]))
        with self.assertRaisesRegex(ValueError, "duplicate feature_id 'A'"):
            score_case(case)
        case = sample_case()
        case["methods"].append(dict(case["methods"][0]))
        with self.assertRaisesRegex(ValueError, "duplicate method name 'original'"):
            score_case(case)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "duplicate.json"
            path.write_text('{"methods": [{"scores": {"A": 1, "A": 2}}]}', encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "duplicate JSON key 'A'"):
                load_case(path)

    def test_reports_both_missing_and_unexpected_ids(self):
        case = sample_case()
        scores = case["methods"][0]["scores"]
        scores["extra"] = scores.pop("C")
        with self.assertRaisesRegex(ValueError, r"missing feature IDs 1 \('C'\).*unexpected feature IDs 1 \('extra'\)"):
            score_case(case)

    def test_rejects_wrong_types_and_nonfinite_values(self):
        for value in (True, "2", None, float("nan"), float("inf"), 10**500):
            with self.subTest(score=value):
                case = sample_case()
                case["methods"][0]["scores"]["A"] = value
                with self.assertRaisesRegex(ValueError, "score for 'A' must be a finite number"):
                    score_case(case)
        with self.assertRaisesRegex(ValueError, "threshold must be a finite number"):
            score_case(sample_case(), threshold=float("-inf"))
        with self.assertRaisesRegex(ValueError, "schema_version 1"):
            score_case({**sample_case(), "schema_version": True})

    def test_top_k_ranges_over_every_selection_in_boundary_tie(self):
        case = sample_case()
        case["features"].append({"feature_id": "E", "is_signal": 1, "group": "mixed"})
        case["methods"][0]["scores"]["E"] = 3
        self.assertNotIn("top_k", score_case(case)["methods"][0])
        bounds = score_case(case, top_k=2)["methods"][0]["top_k"]
        self.assertEqual(bounds, {
            "k": 2, "boundary_score": 2, "boundary_tie_size": 2, "boundary_slots": 1,
            "min_true_positives": 1, "expected_true_positives": 1.5, "max_true_positives": 2,
            "min_precision": 0.5, "expected_precision": 0.75, "max_precision": 1,
        })
        case["features"].reverse()
        self.assertEqual(score_case(case, top_k=2)["methods"][0]["top_k"], bounds)

    def test_top_k_validates_integer_budget_within_feature_count(self):
        for budget in (0, 5, 1.0, True):
            with self.subTest(budget=budget):
                with self.assertRaisesRegex(ValueError, "top_k must be an integer from 1 to 4"):
                    score_case(sample_case(), top_k=budget)


class PairedBootstrapTests(unittest.TestCase):
    def test_paired_identical_rankings_generate_zero_in_every_draw(self):
        case = sample_case()
        case["methods"].append({
            "name": "same ranks",
            "scores": {key: value + 25 for key, value in case["methods"][0]["scores"].items()},
        })
        self.assertNotIn("paired_bootstrap", score_case(case))
        result = score_case(case, bootstrap_samples=50, seed=7)["paired_bootstrap"]
        self.assertEqual(result["reference_method"], "original")
        self.assertEqual(result["stratified_by"], "is_signal")
        self.assertEqual((result["replicates"], result["seed"]), (50, 7))
        self.assertEqual(result["comparisons"], [{
            "candidate_method": "same ranks", "delta": 0, "percentile_interval_95": [0, 0],
        }])

    def test_stratification_keeps_class_share_and_preserves_method_order(self):
        case = sample_case()
        truth = {feature["feature_id"]: feature["is_signal"] for feature in case["features"]}
        case["methods"] = [
            {"name": "perfect", "scores": truth},
            {"name": "reverse", "scores": {feature: 1 - label for feature, label in truth.items()}},
            {"name": "ties", "scores": dict.fromkeys(truth, 0)},
        ]
        result = score_case(case, bootstrap_samples=50)["paired_bootstrap"]
        self.assertEqual(result["comparisons"], [
            {"candidate_method": "reverse", "delta": -0.5, "percentile_interval_95": [-0.5, -0.5]},
            {"candidate_method": "ties", "delta": -0.5, "percentile_interval_95": [-0.5, -0.5]},
        ])

    def test_seed_is_reproducible_even_when_case_rows_reorder(self):
        case = sample_case()
        case["methods"].append({"name": "candidate", "scores": {"A": 1, "B": 2, "C": 3, "D": 0}})
        first = score_case(case, bootstrap_samples=50, seed=28)["paired_bootstrap"]
        lo, hi = first["comparisons"][0]["percentile_interval_95"]
        self.assertLess(lo, hi)
        case["features"].reverse()
        self.assertEqual(score_case(case, bootstrap_samples=50, seed=28)["paired_bootstrap"], first)

    def test_null_delta_without_positives_and_bounds_on_replicates(self):
        case = sample_case()
        with self.assertRaisesRegex(ValueError, "requires at least two methods"):
            score_case(case, bootstrap_samples=1)
        case["methods"].append({"name": "candidate", "scores": case["methods"][0]["scores"]})
        for feature in case["features"]:
            feature["is_signal"] = 0
        result = score_case(case, bootstrap_samples=5)["paired_bootstrap"]
        self.assertEqual(result["comparisons"], [{
            "candidate_method": "candidate", "delta": None, "percentile_interval_95": None,
        }])
        for count in (-1, 2001, True):
            with self.subTest(count=count):
                with self.assertRaisesRegex(ValueError, "bootstrap_samples must be an integer from 0 to 2000"):
                    score_case(case, bootstrap_samples=count)


class BenchmarkCSVTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.truth = Path(directory.name) / "truth.csv"
        self.scores = Path(directory.name) / "scores.csv"
        self.truth.write_text('feature_id,is_signal\n"positive, label",1\nnegative,0\n', encoding="utf-8-sig")
        self.scores.write_text('score,feature_id\n-2,negative\n10,"positive, label"\n', encoding="utf-8")

    def test_exact_alignment_handles_row_and_column_order_bom_and_quoted_ids(self):
        method = score_csv(self.truth, {"Example": self.scores})["methods"][0]
        self.assertEqual(method["name"], "Example")
        self.assertEqual(method["coverage"], {"matched": 2, "expected": 2})
        self.assertEqual(method["average_precision"], 1)
        self.assertEqual(method["auroc"], 1)
        self.assertEqual(method["at_threshold"]["f1"], 1)
        self.assertEqual(method["groups"], [])

    def test_top_k_without_a_boundary_tie_has_one_exact_precision(self):
        top_k = score_csv(self.truth, {"Example": self.scores}, top_k=2)["methods"][0]["top_k"]
        self.assertEqual(top_k, {
            "k": 2, "boundary_score": -2, "boundary_tie_size": 1, "boundary_slots": 1,
            "min_true_positives": 1, "expected_true_positives": 1, "max_true_positives": 1,
            "min_precision": 0.5, "expected_precision": 0.5, "max_precision": 0.5,
        })

    def test_csv_rejects_malformed_duplicate_and_nonfinite_rows(self):
        for table, error in (
            ('feature_id,score\nnegative,-2\nnegative,0\n', "duplicate feature_id 'negative'"),
            ('feature_id,score\nnegative,nan\n', "score must be a finite number"),
            ('feature_id,score\nnegative,\n', "score must be a finite number"),
            ('feature_id,score,extra\nnegative,1,x\n', "expected exactly the columns"),
            ('feature_id,score\nnegative,1,x\n', "expected exactly two fields"),
            ('feature_id,score\nnegative,1\n', "missing feature IDs"),
            ('feature_id,score\nnegative,1\n" positive, label",0\n', "unexpected feature IDs"),
            ('feature_id,score\n', "no feature rows"),
        ):
            with self.subTest(table=table):
                self.scores.write_text(table, encoding="utf-8")
                with self.assertRaisesRegex(ValueError, error):
                    score_csv(self.truth, {"Example": self.scores})

    def test_csv_rejects_labels_other_than_literal_zero_or_one(self):
        self.truth.write_text("feature_id,is_signal\nnegative,1.0\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "is_signal must be 0 or 1"):
            score_csv(self.truth, {"Example": self.scores})


if __name__ == "__main__":
    unittest.main()
