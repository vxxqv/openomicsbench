"""Check that the bundled cases still demonstrate their stated trade-offs."""

import subprocess
import sys
import unittest

from omicsbench.benchmark_lab import load_case, score_case
from workflows.build_benchmark_lab_cases import CASES_DIR, GENERATOR, ROOT


def report_for(case_id, threshold=0.50):
    return score_case(load_case(CASES_DIR / f"{case_id}.json"), threshold=threshold)


def group_result(method, group_id):
    return next(group for group in method["groups"] if group["group"] == group_id)


class BenchmarkCaseDesignTests(unittest.TestCase):
    def test_checked_in_assets_match_the_generator(self):
        result = subprocess.run(
            [sys.executable, GENERATOR, "--check"], cwd=ROOT, capture_output=True, text=True
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("Verified 15", result.stdout)

    def test_no_signal_group_has_no_recall_but_different_false_positives(self):
        quiet, noisy = [
            group_result(method, "background-only")
            for method in report_for("no-signal-group")["methods"]
        ]
        for group in (quiet, noisy):
            self.assertIsNone(group["at_threshold"]["recall"])
            self.assertIsNone(group["auroc"])
        self.assertEqual(quiet["at_threshold"]["fp"], 0)
        self.assertEqual(noisy["at_threshold"]["fp"], 3)

    def test_inverting_a_ranking_complements_auroc(self):
        signal, background = report_for("inverted-ranking")["methods"]
        self.assertGreater(signal["auroc"], 0.5)
        self.assertLess(background["auroc"], 0.5)
        self.assertAlmostEqual(signal["auroc"] + background["auroc"], 1)

    def test_confident_outlier_changes_the_choice_between_ap_and_auroc(self):
        outlier, distributed = report_for("confident-outlier")["methods"]
        self.assertAlmostEqual(outlier["auroc"], 0.9)
        self.assertGreater(outlier["auroc"], distributed["auroc"])
        self.assertLess(outlier["average_precision"], distributed["average_precision"])

    def test_f1_leader_switches_as_the_threshold_changes(self):
        conservative, moderate = [method["at_threshold"]["f1"] for method in report_for("f1-switch")["methods"]]
        self.assertLess(conservative, moderate)
        conservative, moderate = [
            method["at_threshold"]["f1"] for method in report_for("f1-switch", threshold=0.85)["methods"]
        ]
        self.assertGreater(conservative, moderate)

    def test_equal_pooled_recall_hides_the_small_group_at_the_cutoff(self):
        broad, specialist = report_for("small-group-blind-spot")["methods"]
        self.assertAlmostEqual(broad["at_threshold"]["recall"], 28 / 31)
        self.assertEqual(broad["at_threshold"]["recall"], specialist["at_threshold"]["recall"])
        self.assertEqual(group_result(broad, "small-group")["at_threshold"]["recall"], 1)
        self.assertEqual(group_result(specialist, "small-group")["at_threshold"]["recall"], 0)

    def test_score_compression_preserves_rank_metrics_and_maps_the_cutoff(self):
        wide, compressed = report_for("score-scale-compression", threshold=0.70)["methods"]
        self.assertEqual(wide["auroc"], compressed["auroc"])
        self.assertEqual(wide["average_precision"], compressed["average_precision"])
        self.assertNotEqual(wide["at_threshold"]["tp"], compressed["at_threshold"]["tp"])
        _, compressed = report_for("score-scale-compression", threshold=0.60)["methods"]
        for key in ("tp", "fp", "tn", "fn"):
            self.assertEqual(wide["at_threshold"][key], compressed["at_threshold"][key])

    def test_threshold_equal_to_score_includes_all_boundary_rows(self):
        boundary_at_cutoff, _ = report_for("threshold-equality")["methods"]
        boundary_above_cutoff, _ = report_for("threshold-equality", threshold=0.51)["methods"]
        for key in ("tp", "fp"):
            self.assertEqual(
                boundary_at_cutoff["at_threshold"][key] - boundary_above_cutoff["at_threshold"][key], 2
            )

    def test_matched_average_precision_and_false_positives_allow_different_recall(self):
        four_signal, two_signal = report_for("matched-ap-sensitivity")["methods"]
        self.assertAlmostEqual(four_signal["average_precision"], 89 / 150)
        self.assertAlmostEqual(four_signal["average_precision"], two_signal["average_precision"])
        self.assertEqual([method["at_threshold"]["fp"] for method in (four_signal, two_signal)], [1, 1])
        self.assertEqual([method["at_threshold"]["tp"] for method in (four_signal, two_signal)], [4, 2])

    def test_background_hotspot_specificity_and_recall_differ_by_group(self):
        hotspot, adjusted = report_for("background-hotspot")["methods"]
        hotspot_edge = group_result(hotspot, "edge-group")["at_threshold"]
        adjusted_edge = group_result(adjusted, "edge-group")["at_threshold"]
        self.assertAlmostEqual(hotspot["at_threshold"]["specificity"], 41 / 46)
        self.assertAlmostEqual(hotspot_edge["specificity"], 2 / 6)
        self.assertEqual(hotspot_edge["fp"], 4)
        self.assertEqual(adjusted_edge["fp"], 1)
        self.assertEqual(hotspot["at_threshold"]["recall"], 1)
        self.assertEqual(adjusted["at_threshold"]["recall"], 1)


if __name__ == "__main__":
    unittest.main()
