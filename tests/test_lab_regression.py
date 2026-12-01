import copy
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from omicsbench.benchmark_lab import score_case
from omicsbench.lab_regression import compare_reports
from scripts.insert_site_analytics import insert


def case(scores):
    return {
        "schema_version": 1, "id": "demo", "title": "Report comparison",
        "description": "Four labeled features.", "challenge": "Compare reports.",
        "provenance": "Synthetic test data.",
        "features": [
            {"feature_id": "a", "is_signal": 1, "group": "G1"},
            {"feature_id": "b", "is_signal": 0, "group": "G1"},
            {"feature_id": "c", "is_signal": 1, "group": "G2"},
            {"feature_id": "d", "is_signal": 0, "group": "G2"},
        ],
        "methods": [{"name": "method", "scores": dict(zip("abcd", scores))}],
    }


class ReportGuardTests(unittest.TestCase):
    def setUp(self):
        self.baseline = score_case(case([0.9, 0.4, 0.8, 0.1]), top_k=2)
        self.candidate = score_case(case([0.9, 0.4, 0.2, 0.1]), top_k=2)

    def test_tolerated_and_rejected_degradation(self):
        passed = compare_reports(self.baseline, self.candidate, ["average_precision=0.2"])
        self.assertEqual(passed["status"], "pass")
        failed = compare_reports(self.baseline, self.candidate, ["f1=0.05", "worst_group_recall=0.5"])
        self.assertEqual(failed["status"], "fail")
        self.assertEqual(failed["checks"][1]["delta"], -1)

    def test_case_metadata_and_feature_order_are_not_part_of_truth(self):
        altered = case([0.9, 0.4, 0.2, 0.1])
        altered["id"] = "another-id"
        altered["features"].reverse()
        self.assertEqual(score_case(altered)["truth_fingerprint_sha256"],
                         self.candidate["truth_fingerprint_sha256"])
        altered["features"][0]["group"] = "Different"
        with self.assertRaisesRegex(ValueError, "identical feature IDs, labels, and groups"):
            compare_reports(self.baseline, score_case(altered), ["auroc=1"])

    def test_ranking_can_be_compared_across_cutoffs_but_recall_cannot(self):
        different = score_case(case([0.9, 0.4, 0.2, 0.1]), threshold=0.8)
        self.assertEqual(compare_reports(self.baseline, different, ["auroc=1"])["status"], "pass")
        with self.assertRaisesRegex(ValueError, "same finite score cutoff"):
            compare_reports(self.baseline, different, ["recall=1"])

    def test_requires_same_shortlist_size(self):
        different = score_case(case([0.9, 0.4, 0.2, 0.1]), top_k=1)
        with self.assertRaisesRegex(ValueError, "same shortlist size"):
            compare_reports(self.baseline, different, ["top_k_precision=1"])

    def test_checks_renamed_methods_and_missing_values(self):
        renamed = copy.deepcopy(self.candidate)
        renamed["methods"][0]["name"] = "other"
        renamed["methods"][0]["auroc"] = None
        self.assertEqual(compare_reports(self.baseline, renamed, ["auroc=1"],
                                         baseline_method="method", candidate_method="other")["status"], "fail")
        with self.assertRaisesRegex(ValueError, "matching method names"):
            compare_reports(self.baseline, renamed, ["auroc=1"])

    def test_rejects_nonfinite_budgets_and_stale_reports(self):
        with self.assertRaisesRegex(ValueError, "finite measurement"):
            compare_reports(self.baseline, self.candidate, ["auroc=nan"])
        stale = copy.deepcopy(self.candidate)
        del stale["truth_fingerprint_sha256"]
        with self.assertRaisesRegex(ValueError, "valid truth fingerprint"):
            compare_reports(self.baseline, stale, ["auroc=1"])

    def test_reporting_boundary_uses_absolute_roundoff_tolerance(self):
        self.baseline["methods"][0]["auroc"] = 0.9
        self.candidate["methods"][0]["auroc"] = 0.7
        self.assertEqual(compare_reports(self.baseline, self.candidate, ["auroc=0.2"])["status"], "pass")

    def test_malformed_operating_point_is_rejected(self):
        self.candidate["methods"][0]["at_threshold"] = None
        with self.assertRaisesRegex(ValueError, "operating point with a numeric cutoff"):
            compare_reports(self.baseline, self.candidate, ["recall=1"])

    def test_cli_failure_has_exit_two_and_a_machine_readable_report(self):
        with TemporaryDirectory() as directory:
            baseline_path = Path(directory) / "baseline.json"
            candidate_path = Path(directory) / "candidate.json"
            baseline_path.write_text(json.dumps(self.baseline), encoding="utf-8")
            candidate_path.write_text(json.dumps(self.candidate), encoding="utf-8")
            command = [sys.executable, "-m", "omicsbench", "lab", "guard",
                       str(baseline_path), str(candidate_path), "--max-drop", "recall=0"]
            run = subprocess.run(command, capture_output=True, text=True, check=False)
        self.assertEqual(run.returncode, 2, run.stderr)
        self.assertEqual(json.loads(run.stdout)["status"], "fail")


class WorkbenchPrivacyTests(unittest.TestCase):
    def test_site_analytics_excludes_the_local_data_workbench(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            document = "<html><body>Test</body></html>"
            (root / "index.html").write_text(document, encoding="utf-8")
            (root / "workbench.html").write_text(document, encoding="utf-8")
            self.assertEqual(insert(root, "0" * 32), 1)
            self.assertEqual((root / "workbench.html").read_text(encoding="utf-8"), document)
            self.assertIn("beacon.min.js", (root / "index.html").read_text(encoding="utf-8"))
