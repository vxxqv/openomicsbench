import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from omicsbench.taxonomy_assessment import assess_abundance


EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "taxonomy-abundance"
HEADER = "rank\ttaxon_id\tabundance\n"


class TaxonomyAssessmentTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.directory = Path(directory.name)

    def table(self, name, rows):
        path = self.directory / name
        path.write_text(HEADER + rows, encoding="utf-8")
        return path

    def test_example_cli_separates_presence_composition_and_unclassified_weight(self):
        result = subprocess.run(
            [sys.executable, "-m", "omicsbench", "taxon", "assess", str(EXAMPLE / "reference.tsv"),
             str(EXAMPLE / "prediction.tsv")],
            check=True, capture_output=True, text=True,
        )
        report = json.loads(result.stdout)
        self.assertEqual(report["operation"], "taxon_assess")
        self.assertEqual(list(report["ranks"]), ["genus", "species"])
        species = report["ranks"]["species"]
        self.assertEqual(species["presence"]["f1"], 1.0)
        self.assertAlmostEqual(species["composition"]["l1_distance"], 1.2)
        self.assertAlmostEqual(species["composition"]["bray_curtis"], 0.6)
        self.assertEqual(species["unclassified_fraction"], {"reference": 0.2, "prediction": 0.5})
        changes = species["composition"]["largest_differences"]
        self.assertEqual([row["taxon_id"] for row in changes], ["example-a", "example-b"])
        self.assertAlmostEqual(changes[0]["difference"], -0.6)
        genus = report["ranks"]["genus"]
        self.assertEqual(genus["presence"], {
            "true_positives": 1, "false_positives": 1, "false_negatives": 1,
            "precision": 0.5, "recall": 0.5, "f1": 0.5,
        })
        self.assertAlmostEqual(genus["composition"]["bray_curtis"], 0.3)
        self.assertIsNone(genus["unclassified_fraction"]["prediction"])

    def test_bracken_gzip_uses_estimated_counts_for_selected_rank(self):
        reference = self.table("ref.tsv", "genus\t100\t100\nspecies\t101\t3\nspecies\t102\t1\n")
        prediction = self.directory / "profile.bracken.gz"
        with gzip.open(prediction, "wt", encoding="utf-8-sig", newline="") as stream:
            stream.write(
                "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\t"
                "new_est_reads\tfraction_total_reads\n"
                "mock one\t101\tS\t10\t20\t30\t0.7\n"
                "mock two\t102\tS\t10\t0\t10\t0.3\n"
            )
        with self.assertRaisesRegex(ValueError, "prediction is missing requested ranks: genus"):
            assess_abundance(reference, prediction, prediction_format="bracken")
        result = assess_abundance(reference, prediction, prediction_format="bracken", ranks=("S",))
        self.assertEqual(list(result["ranks"]), ["species"])
        self.assertEqual(result["ranks"]["species"]["composition"]["bray_curtis"], 0.0)
        self.assertIsNone(result["ranks"]["species"]["unclassified_fraction"]["prediction"])

    def test_no_positive_calls_leave_composition_undefined(self):
        reference = self.table("ref.tsv", "species\ta\t1\nspecies\tunclassified\t0\n")
        prediction = self.table("pred.tsv", "species\ta\t0\nspecies\t0\t1\n")
        rank = assess_abundance(reference, prediction)["ranks"]["species"]
        self.assertEqual(rank["presence"]["false_negatives"], 1)
        self.assertEqual(rank["presence"]["f1"], 0.0)
        self.assertIsNone(rank["presence"]["precision"])
        self.assertIsNone(rank["composition"])
        self.assertEqual(rank["unclassified_fraction"], {"reference": 0.0, "prediction": 1.0})
        empty = self.table("zero.tsv", "species\t0\t0\n")
        rank = assess_abundance(empty, empty)["ranks"]["species"]
        self.assertIsNone(rank["presence"]["recall"])
        self.assertIsNone(rank["presence"]["f1"])
        self.assertIsNone(rank["unclassified_fraction"]["reference"])

    def test_detail_limit_does_not_change_distance_with_large_weights(self):
        reference = self.table("ref.tsv", "species\ta\t1e308\nspecies\tb\t1e308\n")
        prediction = self.table("pred.tsv", "species\tc\t1e308\nspecies\td\t1e308\n")
        rank = assess_abundance(reference, prediction, detail_limit=1)["ranks"]["species"]
        self.assertEqual(rank["composition"]["bray_curtis"], 1.0)
        self.assertEqual([row["taxon_id"] for row in rank["composition"]["largest_differences"]], ["a"])

    def test_invalid_data_cannot_be_scored(self):
        reference = self.table("ref.tsv", "species\ta\t1\n")
        for rows, message in [
            ("species\ta\tNaN\n", "finite, nonnegative"),
            ("species\ta\t-1\n", "finite, nonnegative"),
            ("species\ta\tInf\n", "finite, nonnegative"),
            ("species\ta\n", "row length"),
            ("unknown\ta\t1\n", "unsupported rank"),
            ("species\t0\t1\nS\tunclassified\t1\n", "duplicate identifier"),
            ("", "no abundance rows"),
        ]:
            with self.subTest(rows=rows):
                prediction = self.table("pred.tsv", rows)
                with self.assertRaisesRegex(ValueError, message):
                    assess_abundance(reference, prediction)

    def test_cli_reports_invalid_input_without_partial_json(self):
        prediction = self.table("pred.tsv", "genus\ta\t1\n")
        result = subprocess.run(
            [sys.executable, "-m", "omicsbench", "taxon", "assess", str(EXAMPLE / "reference.tsv"),
             str(prediction)],
            capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 1)
        self.assertEqual(result.stdout, "")
        self.assertIn("prediction is missing requested ranks: species", result.stderr)
