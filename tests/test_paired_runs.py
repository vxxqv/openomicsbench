import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from omicsbench.paired_runs import compare_runs


EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "paired-runs"


def case(identifier, score, *, assay="example", comparator="exact_match", manifest="a" * 64):
    return {
        "id": identifier,
        "assay": assay,
        "comparator": comparator,
        "benchmark_manifest_sha256": manifest,
        "status": "pass",
        "details": {"metrics": {"f1": score}},
    }


class PairedRunTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)

    def write_report(self, name, cases):
        path = self.root / name
        path.write_text(json.dumps({"operation": "evaluate", "results": cases}), encoding="utf-8")
        return path

    def test_cli_example_fails_on_a_case_even_if_average_improves(self):
        output = self.root / "comparison.json"
        result = subprocess.run(
            [sys.executable, "-m", "omicsbench", "suite", "compare-runs", str(EXAMPLE / "accepted.json"),
             str(EXAMPLE / "candidate.json"), "--absolute-tolerance", "0.02", "--json", str(output)],
            capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 2, result.stderr)
        report = json.loads(output.read_text(encoding="utf-8"))
        self.assertEqual(report["operation"], "compare_runs")
        self.assertEqual(report["schema_version"], "1.0")
        self.assertEqual(report["summary"]["matched"], 2)
        self.assertEqual(report["summary"]["failed"], 1)
        self.assertEqual(report["results"][1]["id"], "example-b")
        self.assertIn("interval_f1 decreased", report["results"][1]["reason"])
        metric = report["assays"]["example"]["interval_overlap"]["interval_f1"]
        self.assertEqual(metric["pairs"], 2)
        self.assertAlmostEqual(metric["mean_delta"], 0.01)
        low, high = metric["mean_resampling_interval_95"]
        self.assertAlmostEqual(low, -0.06)
        self.assertAlmostEqual(high, 0.08)

    def test_changed_references_and_missing_cases_never_enter_the_interval(self):
        baseline = self.write_report("baseline.json", [
            case("changed", 0.9), case("missing", 0.7), case("unverifiable", 0.9, manifest=""),
        ])
        candidate = self.write_report("candidate.json", [
            case("changed", 0.4, manifest="b" * 64), case("added", 0.7), case("unverifiable", 1.0),
        ])
        report = compare_runs(baseline, candidate)
        self.assertEqual(report["assays"], {})
        self.assertEqual(report["summary"], {
            "total": 4, "passed": 0, "failed": 3, "skipped": 1, "status": "fail",
            "matched": 0, "added": 1, "missing": 1, "incompatible": 2,
        })
        self.assertIn("benchmark_manifest_sha256", report["results"][1]["reason"])

    def test_keeps_comparators_separate_and_flags_dropped_metrics(self):
        lost = case("lost", 0.0)
        lost["details"]["metrics"] = {}
        baseline = self.write_report("baseline.json", [
            case("pair-1", 0.5), case("lost", 0.7), case("pair-2", 0.4, comparator="alternate"),
        ])
        candidate = self.write_report("candidate.json", [
            case("pair-1", 0.7), lost, case("pair-2", 0.2, comparator="alternate"),
        ])
        report = compare_runs(baseline, candidate, 0.25)
        self.assertEqual(report["summary"]["matched"], 3)
        self.assertEqual(report["summary"]["failed"], 1)
        self.assertIn("missing baseline metrics: f1", report["results"][0]["reason"])
        metrics = report["assays"]["example"]
        self.assertAlmostEqual(metrics["exact_match"]["f1"]["mean_delta"], 0.2)
        self.assertAlmostEqual(metrics["alternate"]["f1"]["mean_delta"], -0.2)
        self.assertIsNone(metrics["alternate"]["f1"]["mean_resampling_interval_95"])

    def test_invalid_status_is_rejected(self):
        item = case("case", 0.5)
        item["status"] = "pending"
        baseline = self.write_report("baseline.json", [item])
        with self.assertRaisesRegex(ValueError, "expected a pass, fail or skipped"):
            compare_runs(baseline, baseline)
