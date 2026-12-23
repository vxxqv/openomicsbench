"""Golden examples for the four result-table contracts."""

import io
import json
import math
import sys
import tempfile
import unittest
from collections import Counter
from contextlib import redirect_stdout, redirect_stderr
from pathlib import Path
from unittest.mock import patch

from omicsbench.cli import main
from omicsbench.studio import cases, compare, parse_table, score, suite, table


class StudioTests(unittest.TestCase):
    def test_coverage_and_identity(self):
        self.assertEqual(len({c["id"] for c in cases()}), 16)
        self.assertEqual(Counter(c["family"] for c in suite()), {
            "taxonomy": 5, "peaks": 5, "expression": 3, "mixture": 3,
        })
        for c in cases():
            with self.subTest(case=c["id"]):
                kind = c["family"]
                ref = table(kind, c["reference"])
                result = score(kind, ref, table(kind, reversed(c["reference"])))
                self.assertEqual(result["reference_sha256"], result["predictions_sha256"])
                self.assertEqual(result["errors"], [])
                expected = 1 if kind in {"taxonomy", "peaks"} else 0
                self.assertEqual(result["metrics"][result["primary"]], expected)

    def test_swap_is_invisible_to_abundance(self):
        c = next(c for c in cases() if c["id"] == "tax-swap")
        r = score("taxonomy", table("taxonomy", c["reference"]), table("taxonomy", c["A"]))
        self.assertEqual(r["metrics"]["abundance_tv"], 0)
        self.assertAlmostEqual(r["metrics"]["accuracy"], 1/3)
        self.assertEqual(len(r["errors"]), 8)

    def test_prediction_only_label_counts(self):
        ref = "read\tlabel\nx\tA\ny\tA\n"
        r = score("taxonomy", ref, "read\tlabel\ny\t?\nx\tA\n")
        self.assertAlmostEqual(r["metrics"]["macro_f1"], 1/3)
        self.assertEqual(r["metrics"]["unassigned"], .5)

    def test_augmenting_path_required(self):
        ref = "chrom\tstart\tend\nx\t0\t10\nx\t5\t15\n"
        pred = "chrom\tstart\tend\nx\t0\t5\nx\t1\t11\n"
        r = score("peaks", ref, pred)
        self.assertEqual(r["metrics"]["matched"], 2)
        self.assertEqual(score("peaks", ref, pred, cutoff=.61)["metrics"]["matched"], 1)

    def test_empty_or_disjoint_calls(self):
        h = "chrom\tstart\tend\n"
        for pred in [h, h+"x\t10\t20\n", h+"y\t0\t10\n"]:
            self.assertEqual(score("peaks", h+"x\t0\t10\n", pred)["metrics"]["f1"], 0)

    def test_expression_and_direction(self):
        ref = "feature\tvalue\nx\t1\ny\t4\n"
        a = "feature\tvalue\nx\t3\ny\t2\n"
        r = compare("expression", ref, a, ref)
        self.assertEqual(r["A"]["metrics"]["bias"], 0)
        self.assertEqual(r["A"]["metrics"]["rmse"], 2)
        self.assertEqual(r["improvement"], 2)

    def test_sample_weighting(self):
        ref = "sample\tcomponent\tfraction\ns1\tA\t1\ns1\tB\t0\ns2\tA\t1\n"
        alt = "sample\tcomponent\tfraction\ns1\tA\t0.75\ns1\tB\t0.25\ns2\tA\t1\n"
        r = score("mixture", ref, alt)
        self.assertEqual(r["metrics"]["mean_tv"], .125)
        self.assertEqual(r["details"]["sample_tv"], {"s1": .25, "s2": 0})

    def test_reject_malformed_tables(self):
        for family, text in [
            ("peaks", "chrom\tstart\tend\nx\t3\t3"),
            ("peaks", "chrom\tstart\tend\nx\t1\t2\nx\t01\t2"),
            ("peaks", "chrom\tstart\tend\nx\t-1\t2"),
            ("taxonomy", "read\tlabel\nr\tA\nr\tB"),
            ("mixture", "sample\tcomponent\tfraction\ns\tA\t.8"),
            ("expression", "feature\tvalue\nx\tNaN"),
            ("expression", "feature\tvalue\nx\t1e500"),
            ("expression", "feature\tvalue\nx\t-1"),
            ("expression", "feature\tvalue\nx\t2\t3"),
        ]:
            with self.subTest(family=family, text=text), self.assertRaises(ValueError):
                parse_table(family, text)
        with self.assertRaisesRegex(ValueError, "keys"):
            score("taxonomy", "read\tlabel\na\tx", "read\tlabel\nb\tx")
        for cutoff in (0, -1, 1.01, math.nan):
            with self.assertRaises(ValueError):
                score("peaks", "chrom\tstart\tend\nx\t0\t1", "chrom\tstart\tend", cutoff=cutoff)

    def cli(self, *argv, code=0):
        output = io.StringIO()
        with patch.object(sys, "argv", ["omicsbench", "studio", *map(str, argv)]), \
                redirect_stdout(output), redirect_stderr(io.StringIO()):
            try:
                main()
            except SystemExit as e:
                self.assertEqual(e.code, code)
            else:
                self.assertEqual(code, 0)
        return json.loads(output.getvalue()) if output.getvalue() else None

    def test_cli_gate_and_sweep(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)/"peaks"
            self.cli("export", "peak-shift", folder)
            self.cli("export", "peak-shift", folder, code=1)
            ref, a, b = [folder/f"{key}.tsv" for key in ("reference","A","B")]
            self.assertEqual(self.cli("validate", "peaks", ref, a)["status"], "valid")
            self.assertEqual(self.cli("guard", "peaks", ref, a, b, code=2)["status"], "fail")
            self.assertEqual(self.cli("guard", "peaks", ref, a, b, "--cutoff", ".75")["status"], "pass")
            self.cli("guard", "peaks", ref, a, b, "--max-drop", "nan", code=1)
            curve = self.cli("sweep", ref, a, "--at", .5, "--at", .75)
            self.assertEqual([p["matched"] for p in curve], [3, 1])
            out = folder/"result.json"
            self.cli("score", "peaks", ref, a, "--json", out)
            previous = out.read_bytes()
            self.cli("score", "peaks", ref, b, "--json", out, code=1)
            self.assertEqual(previous, out.read_bytes())
