import argparse
from copy import deepcopy
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from omicsbench.lab_cli import add_lab_parser, run_lab_command
from omicsbench.lab_holdout import evaluate_holdout, load_split


def fixture():
    rows = [
        ("A", 1, "shared", 5), ("B", 1, "tune-only", 3),
        ("C", 0, "shared", 4), ("D", 0, "tune-only", -1),
        ("E", 1, "shared", 9), ("F", 1, "held-only", -2),
        ("G", 0, "shared", 3), ("H", 0, "held-only", 12),
    ]
    return {
        "schema_version": 1,
        "id": "test-split",
        "title": "Test cutoff before distribution shifts",
        "description": "Hand-calculated operating point and held-out results.",
        "challenge": "The held-out negative scores are higher.",
        "provenance": {"kind": "synthetic"},
        "features": [
            {"feature_id": identifier, "is_signal": label, "group": group}
            for identifier, label, group, _ in rows
        ],
        "methods": [{"name": "Original scale", "scores": {identifier: score for identifier, _, _, score in rows}}],
    }, {identifier: "tune" if index < 4 else "test" for index, (identifier, *_) in enumerate(rows)}


class HoldoutTests(unittest.TestCase):
    def test_frozen_threshold_and_explicit_stage_denominators(self):
        case, split = fixture()
        original = deepcopy(case)
        report = evaluate_holdout(case, split=split, min_precision=0.6, min_recall=0.75, max_false_positives=1)
        decision = report["methods"][0]
        self.assertEqual(case, original)
        self.assertEqual(decision["status"], "selected")
        self.assertEqual(decision["threshold"], 3)
        self.assertEqual(report["split"]["method"], "provided")
        self.assertIsNone(report["split"]["seed"])
        self.assertEqual(report["split"]["shared_groups"], ["shared"])
        self.assertEqual(report["split"]["tune"]["feature_ids"], ["A", "B", "C", "D"])
        self.assertEqual(report["split"]["test"]["feature_ids"], ["E", "F", "G", "H"])
        self.assertEqual(decision["tune"]["at_threshold"]["precision"], 2 / 3)
        self.assertEqual(decision["tune"]["at_threshold"]["recall"], 1)
        self.assertEqual((decision["test"]["feature_count"], decision["test"]["positive_count"]), (4, 2))
        test_point = decision["test"]["at_threshold"]
        self.assertEqual(test_point["threshold"], 3)
        self.assertEqual((test_point["tp"], test_point["fp"], test_point["tn"], test_point["fn"]), (1, 2, 0, 1))
        self.assertEqual(decision["test"]["status"], "evaluated")
        self.assertFalse(decision["test"]["meets_tune_constraints"])
        held, shared = decision["test"]["groups"]
        self.assertEqual((held["group"], shared["group"]), ("held-only", "shared"))
        self.assertEqual((held["feature_count"], held["positive_count"], held["negative_count"]), (2, 1, 1))
        self.assertEqual(held["at_threshold"]["fn"], 1)
        self.assertEqual(shared["at_threshold"]["tp"], 1)

    def test_test_score_and_label_changes_do_not_change_selection(self):
        case, split = fixture()
        before = evaluate_holdout(case, split=split)["methods"][0]
        case["methods"][0]["scores"].update(dict.fromkeys(("E", "F", "G", "H"), -500))
        case["features"][4]["is_signal"], case["features"][6]["is_signal"] = 0, 1
        after = evaluate_holdout(case, split=split)["methods"][0]
        self.assertEqual(after["threshold"], before["threshold"])
        self.assertEqual(after["tune"], before["tune"])
        self.assertNotEqual(after["test"]["at_threshold"], before["test"]["at_threshold"])
        self.assertEqual(after["test"]["status"], "no_calls")
        self.assertIsNone(after["test"]["at_threshold"]["precision"])

    def test_call_none_and_unattainable_are_distinct_and_serializable(self):
        case, split = fixture()
        case["methods"][0]["scores"]["C"] = 20
        no_calls = evaluate_holdout(case, split=split, max_false_positives=0)["methods"][0]
        self.assertEqual(no_calls["status"], "no_calls")
        self.assertIsNone(no_calls["threshold"])
        self.assertEqual(no_calls["test"]["at_threshold"]["fn"], 2)
        self.assertEqual(no_calls["test"]["at_threshold"]["tn"], 2)
        self.assertTrue(no_calls["test"]["meets_tune_constraints"])
        unattainable = evaluate_holdout(case, split=split, min_recall=0.1, max_false_positives=0)["methods"][0]
        self.assertEqual(unattainable["status"], "unattainable")
        self.assertIsNone(unattainable["tune"]["at_threshold"])
        self.assertIsNone(unattainable["test"]["at_threshold"])
        self.assertEqual(unattainable["test"]["status"], "not_evaluated")
        self.assertIsNone(unattainable["test"]["meets_tune_constraints"])
        json.dumps(unattainable, allow_nan=False)

    def test_seeded_split_is_stratified_stable_and_has_no_overlap(self):
        case, _ = fixture()
        first = evaluate_holdout(case, test_fraction=0.26, seed=16)["split"]
        case["features"].reverse()
        second = evaluate_holdout(case, test_fraction=0.26, seed=16)["split"]
        self.assertEqual(first, second)
        self.assertEqual(first["actual_test_fraction"], 0.25)
        self.assertEqual((first["test"]["positive_count"], first["test"]["negative_count"]), (1, 1))
        self.assertEqual((first["tune"]["positive_count"], first["tune"]["negative_count"]), (3, 3))
        tune_ids = set(first["tune"]["feature_ids"])
        test_ids = set(first["test"]["feature_ids"])
        self.assertFalse(tune_ids & test_ids)
        self.assertEqual(tune_ids | test_ids, set(case["methods"][0]["scores"]))

    def test_split_must_cover_ids_and_give_each_stage_both_classes(self):
        case, split = fixture()
        with self.assertRaisesRegex(ValueError, "An explicit split cannot be combined"):
            evaluate_holdout(case, split=split, seed=5)
        with self.assertRaisesRegex(ValueError, "test_fraction must be strictly between 0 and 1"):
            evaluate_holdout(case, test_fraction=1)
        with self.assertRaisesRegex(ValueError, "1 missing, 1 unexpected"):
            evaluate_holdout(case, split={key: value for key, value in split.items() if key != "E"} | {"x": "tune"})
        with self.assertRaisesRegex(ValueError, "must be tune or test"):
            evaluate_holdout(case, split=split | {"A": "validation"})
        with self.assertRaisesRegex(ValueError, "test split must contain both"):
            evaluate_holdout(case, split=split | {"E": "tune", "F": "tune"})
        for feature in case["features"][1:]:
            feature["is_signal"] = 0
        with self.assertRaisesRegex(ValueError, "at least two features of each class"):
            evaluate_holdout(case)

    def test_nonfinite_test_scores_and_mismatched_method_ids_are_rejected(self):
        case, split = fixture()
        case["methods"][0]["scores"]["E"] = float("nan")
        with self.assertRaisesRegex(ValueError, "score for 'E' must be a finite number"):
            evaluate_holdout(case, split=split)
        del case["methods"][0]["scores"]["E"]
        with self.assertRaisesRegex(ValueError, "feature IDs must match truth exactly"):
            evaluate_holdout(case, split=split)


class HoldoutCommandTests(unittest.TestCase):
    def test_csv_split_round_trip_and_duplicate_rejection(self):
        case, assignments = fixture()
        with TemporaryDirectory() as directory:
            folder = Path(directory)
            split = folder / "split.csv"
            truth = folder / "truth.csv"
            groups = folder / "groups.csv"
            scores = folder / "scores.csv"
            content = "feature_id,split\n" + "".join(f"{key},{value}\n" for key, value in assignments.items())
            split.write_text(content, encoding="utf-8")
            truth.write_text("feature_id,is_signal\n" + "".join(
                f"{row['feature_id']},{row['is_signal']}\n" for row in case["features"]
            ), encoding="utf-8")
            groups.write_text("feature_id,group\n" + "".join(
                f"{row['feature_id']},{row['group']}\n" for row in case["features"]
            ), encoding="utf-8")
            scores.write_text("feature_id,score\n" + "".join(
                f"{identifier},{score}\n" for identifier, score in case["methods"][0]["scores"].items()
            ), encoding="utf-8")
            parser = argparse.ArgumentParser()
            add_lab_parser(parser.add_subparsers(required=True))
            args = parser.parse_args([
                "lab", "holdout", "--truth", str(truth), "--method", f"Original scale={scores}",
                "--groups", str(groups), "--split", str(split), "--min-recall", "0.75", "--max-fp", "1",
            ])
            report = run_lab_command(args)
            self.assertEqual(report["operation"], "holdout")
            self.assertEqual(report["methods"][0]["threshold"], 3)
            self.assertEqual(len(report["methods"][0]["test"]["groups"]), 2)
            split.write_text(content + "B,test\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "duplicate feature_id 'B'"):
                load_split(split)


if __name__ == "__main__":
    unittest.main()
