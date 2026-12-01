import json
import math
import unittest

from omicsbench.lab_calibration import calibrate_case


def fixture():
    return {
        "schema_version": 1,
        "id": "probability-example",
        "title": "Probability example",
        "description": "Four labeled features with tied forecasts.",
        "challenge": "A pooled bin can hide sparse behavior.",
        "provenance": {"kind": "synthetic"},
        "features": [
            {"feature_id": "a", "is_signal": 0, "group": "majority"},
            {"feature_id": "b", "is_signal": 0, "group": "majority"},
            {"feature_id": "c", "is_signal": 1, "group": "rare"},
            {"feature_id": "d", "is_signal": 1, "group": "majority"},
        ],
        "methods": [{"name": "forecast", "scores": {"a": 0, "b": 0.5, "c": 0.5, "d": 1}}],
    }


class CalibrationTests(unittest.TestCase):
    def test_hand_computed_statistics_and_boundary_ties(self):
        report = calibrate_case(fixture(), bins=2)
        self.assertEqual((report["id"], report["feature_count"], report["bin_count"]), ("probability-example", 4, 2))
        result = report["methods"][0]
        self.assertEqual(result["observed_rate"], 0.5)
        self.assertEqual(result["mean_probability"], 0.5)
        self.assertEqual(result["brier_score"], 0.125)
        self.assertEqual(result["brier_reference"], 0.25)
        self.assertEqual(result["brier_skill"], 0.5)
        self.assertEqual(result["log_loss"], math.log(2) / 2)
        self.assertEqual(result["ece"], 0)
        self.assertEqual(result["bins"], [
            {"lower": 0, "upper": 0.5, "count": 1, "event_count": 0, "observed_rate": 0, "mean_probability": 0},
            {
                "lower": 0.5, "upper": 1, "count": 3, "event_count": 2,
                "observed_rate": 2 / 3, "mean_probability": 2 / 3,
            },
        ])

    def test_rounding_does_not_move_observations_at_decimal_bin_edges(self):
        case = fixture()
        case["methods"][0]["scores"] = {"a": 0, "b": math.nextafter(0.58, 0), "c": 0.58, "d": 1}
        bucket = calibrate_case(case, bins=100)["methods"][0]["bins"]
        self.assertEqual(bucket[57]["count"], 1)
        self.assertEqual(bucket[57]["event_count"], 0)
        self.assertEqual(bucket[58]["count"], 1)
        self.assertEqual(bucket[58]["event_count"], 1)
        self.assertEqual(bucket[99]["mean_probability"], 1)
        self.assertEqual(bucket[1]["count"], 0)
        self.assertIsNone(bucket[1]["observed_rate"])
        self.assertIsNone(bucket[1]["mean_probability"])

    def test_rare_group_keeps_its_empirical_rate_and_undefined_skill(self):
        result = calibrate_case(fixture(), bins=2)["methods"][0]
        majority, rare = result["groups"]
        self.assertEqual((majority["group"], rare["group"]), ("majority", "rare"))
        self.assertAlmostEqual(majority["brier_reference"], 2 / 9)
        self.assertAlmostEqual(majority["brier_skill"], 5 / 8)
        self.assertEqual(rare["feature_count"], 1)
        self.assertEqual(rare["observed_rate"], 1)
        self.assertEqual(rare["brier_reference"], 0)
        self.assertIsNone(rare["brier_skill"])
        self.assertEqual(rare["ece"], 0.5)
        self.assertEqual(rare["log_loss"], math.log(2))
        self.assertIn('"brier_skill": null', json.dumps(result, allow_nan=False))

    def test_impossible_endpoint_outcomes_do_not_clip_log_loss(self):
        case = fixture()
        case["methods"][0]["scores"] = {"a": 1, "b": 0, "c": 0, "d": 1}
        result = calibrate_case(case, bins=2)["methods"][0]
        self.assertEqual(result["impossible_outcomes"], 2)
        self.assertIsNone(result["log_loss"])
        self.assertEqual(result["brier_score"], 0.5)
        self.assertEqual(result["brier_skill"], -1)
        self.assertEqual(result["ece"], 0.5)
        self.assertEqual([group["impossible_outcomes"] for group in result["groups"]], [1, 1])

    def test_finite_scores_in_closed_probability_interval_and_bounded_bins_required(self):
        for value in (1.01, -0.01, True, "0.5", float("nan"), float("inf")):
            with self.subTest(value=value):
                case = fixture()
                case["methods"][0]["scores"]["a"] = value
                with self.assertRaisesRegex(ValueError, "probability for 'a' must"):
                    calibrate_case(case)
        for count in (0, 101, 2.0, True):
            with self.subTest(count=count):
                with self.assertRaisesRegex(ValueError, "bins must be an integer from 1 to 100"):
                    calibrate_case(fixture(), bins=count)

    def test_exact_ids_and_unique_methods_are_required(self):
        case = fixture()
        case["features"].append(case["features"][0])
        with self.assertRaisesRegex(ValueError, "duplicate feature_id 'a'"):
            calibrate_case(case)
        case = fixture()
        scores = case["methods"][0]["scores"]
        scores["other"] = scores.pop("b")
        with self.assertRaisesRegex(ValueError, "feature IDs must match truth exactly"):
            calibrate_case(case)
        case = fixture()
        case["methods"].append(case["methods"][0])
        with self.assertRaisesRegex(ValueError, "duplicate method name 'forecast'"):
            calibrate_case(case)


if __name__ == "__main__":
    unittest.main()
