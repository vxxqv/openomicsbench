import copy
import json
import unittest

from omicsbench.lab_audit import audit_case


def example_case():
    return {
        "schema_version": 1,
        "id": "audit-fixture",
        "title": "Synthetic ranking audit",
        "description": "Four controlled observations and a tied score.",
        "challenge": "Check the ranks and class coverage.",
        "provenance": {"kind": "synthetic"},
        "features": [
            {"feature_id": "A", "is_signal": 1, "group": "mixed"},
            {"feature_id": "B", "is_signal": 0, "group": "mixed"},
            {"feature_id": "C", "is_signal": 1, "group": "signal-only"},
            {"feature_id": "D", "is_signal": 0, "group": "background-only"},
        ],
        "methods": [{"name": "baseline", "scores": {"A": 3, "B": 3, "C": 2, "D": -1}}],
    }


class LabAuditTests(unittest.TestCase):
    def test_coverage_group_prevalence_and_tie_diagnostics(self):
        report = audit_case(example_case())
        self.assertEqual(report["schema_version"], 1)
        self.assertEqual(report["id"], "audit-fixture")
        self.assertRegex(report["fingerprint_sha256"], r"^[0-9a-f]{64}$")
        self.assertEqual(
            {key: report[key] for key in (
                "feature_count", "positive_count", "negative_count", "prevalence", "group_count", "method_count"
            )},
            {
                "feature_count": 4, "positive_count": 2, "negative_count": 2, "prevalence": 0.5,
                "group_count": 3, "method_count": 1,
            },
        )
        groups = {group["group"]: group for group in report["groups"]}
        self.assertEqual(groups["mixed"], {
            "group": "mixed", "feature_count": 2, "positive_count": 1, "negative_count": 1, "prevalence": 0.5,
        })
        self.assertEqual(groups["signal-only"]["prevalence"], 1.0)
        self.assertEqual(groups["background-only"]["prevalence"], 0.0)
        method = report["methods"][0]
        self.assertEqual(method["coverage"], {"matched": 4, "expected": 4})
        self.assertEqual((method["score_min"], method["score_max"], method["distinct_scores"]), (-1, 3, 3))
        self.assertEqual((method["tie_bucket_count"], method["tied_feature_count"], method["largest_tie_bucket"]), (1, 2, 2))
        self.assertEqual(method["tie_buckets"], [{"score": 3, "feature_count": 2}])
        self.assertFalse(method["constant_scores"])
        self.assertFalse(method["near_constant_scores"])
        self.assertEqual([flag["group"] for flag in report["flags"] if flag["code"] == "single_class_group"],
                         ["background-only", "signal-only"])
        self.assertIn("tied_scores", {flag["code"] for flag in report["flags"]})
        self.assertEqual(report["comparisons"], [])

    def test_pairs_distinguish_same_scores_same_ties_and_different_ties(self):
        case = example_case()
        baseline = case["methods"][0]["scores"]
        case["methods"].extend([
            {"name": "copied", "scores": {key: float(value) for key, value in baseline.items()}},
            {"name": "inverted", "scores": {key: -value for key, value in baseline.items()}},
            {"name": "reweighted", "scores": {key: 2 * value + 0.5 for key, value in baseline.items()}},
            {"name": "shifted-tie", "scores": {**baseline, "B": 2}},
        ])
        report = audit_case(case)
        pairs = {tuple(row["methods"]): row for row in report["comparisons"]}
        copied = pairs["baseline", "copied"]
        self.assertTrue(copied["identical_scores"])
        self.assertTrue(copied["identical_ordering"])
        self.assertEqual(copied["spearman_rho"], 1)
        reweighted = pairs["baseline", "reweighted"]
        self.assertFalse(reweighted["identical_scores"])
        self.assertTrue(reweighted["identical_ordering"])
        self.assertEqual(reweighted["spearman_rho"], 1)
        self.assertEqual(pairs["baseline", "inverted"]["spearman_rho"], -1)
        changed = pairs["baseline", "shifted-tie"]
        self.assertFalse(changed["identical_ordering"])
        self.assertAlmostEqual(changed["spearman_rho"], 5 / 6)
        comparison_flags = {
            (flag["code"], tuple(flag["methods"])) for flag in report["flags"] if "methods" in flag
        }
        self.assertIn(("identical_scores", ("baseline", "copied")), comparison_flags)
        self.assertIn(("identical_ordering", ("baseline", "reweighted")), comparison_flags)

    def test_constant_nearly_constant_and_very_wide_finite_scores(self):
        case = example_case()
        case["methods"] = [
            {"name": "constant", "scores": dict.fromkeys("ABCD", 0)},
            {"name": "tiny", "scores": dict(zip("ABCD", [-1e-14, 0, 1e-14, 2e-14]))},
            {"name": "wide", "scores": dict(zip("ABCD", [-1e308, -1, 1, 1e308]))},
        ]
        report = audit_case(case)
        methods = {entry["name"]: entry for entry in report["methods"]}
        self.assertTrue(methods["constant"]["constant_scores"])
        self.assertEqual(methods["constant"]["tie_buckets"], [{"score": 0, "feature_count": 4}])
        self.assertFalse(methods["constant"]["near_constant_scores"])
        self.assertTrue(methods["tiny"]["near_constant_scores"])
        self.assertEqual(methods["tiny"]["tie_buckets"], [])
        self.assertFalse(methods["wide"]["near_constant_scores"])
        self.assertEqual((methods["wide"]["score_min"], methods["wide"]["score_max"]), (-1e308, 1e308))
        for pair in report["comparisons"]:
            if "constant" in pair["methods"]:
                self.assertIsNone(pair["spearman_rho"])
        self.assertIn("constant_scores", {flag["code"] for flag in report["flags"]})
        self.assertIn("near_constant_scores", {flag["code"] for flag in report["flags"]})
        json.dumps(report, allow_nan=False)

    def test_fingerprint_uses_scoring_content_and_ignores_input_order(self):
        case = example_case()
        case["methods"][0]["scores"]["D"] = -0.0
        case["methods"].append({"name": "second", "scores": dict.fromkeys("ABCD", 1)})
        baseline = audit_case(case)
        shuffled = copy.deepcopy(case)
        shuffled["features"].reverse()
        shuffled["methods"].reverse()
        for method in shuffled["methods"]:
            method["scores"] = dict(reversed(list(method["scores"].items())))
        shuffled["methods"][1]["scores"]["D"] = 0
        shuffled["title"] = "Edited title"
        shuffled["provenance"] = "Edited provenance"
        self.assertEqual(audit_case(shuffled), baseline)
        for field, value in (("is_signal", 0), ("group", "moved")):
            with self.subTest(field=field):
                edited = copy.deepcopy(case)
                edited["features"][0][field] = value
                self.assertNotEqual(audit_case(edited)["fingerprint_sha256"], baseline["fingerprint_sha256"])
        edited = copy.deepcopy(case)
        edited["methods"][0]["scores"]["A"] = 5
        self.assertNotEqual(audit_case(edited)["fingerprint_sha256"], baseline["fingerprint_sha256"])

    def test_validation_and_single_class_case(self):
        case = example_case()
        for feature in case["features"]:
            feature["is_signal"] = 0
        report = audit_case(case)
        self.assertEqual(report["prevalence"], 0.0)
        self.assertEqual(report["flags"][0]["code"], "single_class_case")
        case["methods"][0]["scores"]["extra"] = case["methods"][0]["scores"].pop("A")
        with self.assertRaisesRegex(ValueError, "missing feature IDs.*unexpected feature IDs"):
            audit_case(case)
        case = example_case()
        case["features"].append(dict(case["features"][0]))
        with self.assertRaisesRegex(ValueError, "duplicate feature_id"):
            audit_case(case)
        case = example_case()
        case["methods"][0]["scores"]["A"] = float("inf")
        with self.assertRaisesRegex(ValueError, "must be a finite number"):
            audit_case(case)


if __name__ == "__main__":
    unittest.main()
