import json
import tempfile
import unittest
from pathlib import Path

from omicsbench.taxonomy_assessment import assess_abundance
from scripts.build_abundance_demo import build_demo


class AbundanceDemoTests(unittest.TestCase):
    def test_downloads_match_the_reports_displayed_on_the_site(self):
        with tempfile.TemporaryDirectory() as directory:
            site = Path(directory)
            build_demo(site)
            data = json.loads((site / "abundance-data.json").read_text(encoding="utf-8"))
            self.assertEqual([case["id"] for case in data], ["shifted", "matched", "missing", "unclassified"])

            for case in data:
                with self.subTest(case=case["id"]):
                    reference = site / case["reference"]
                    prediction = site / case["prediction"]
                    report = json.loads((site / case["report"]).read_text(encoding="utf-8"))
                    self.assertFalse(Path(report["reference"]).is_absolute())
                    self.assertFalse(Path(report["prediction"]).is_absolute())
                    self.assertEqual(case["ranks"], report["ranks"])
                    self.assertEqual(report["ranks"], assess_abundance(reference, prediction)["ranks"])

            shifted, matched, missing, unclassified = [case["ranks"]["species"] for case in data]
            self.assertEqual(shifted["presence"]["f1"], 1.0)
            self.assertAlmostEqual(shifted["composition"]["bray_curtis"], 0.6)
            self.assertEqual(matched["composition"]["bray_curtis"], 0.0)
            self.assertEqual(missing["presence"]["recall"], 0.5)
            self.assertIsNone(unclassified["composition"])
            self.assertEqual(unclassified["unclassified_fraction"]["prediction"], 1.0)
