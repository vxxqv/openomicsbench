import argparse
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

from omicsbench.lab_cli import add_lab_parser, run_lab_command


class LabCommandTests(unittest.TestCase):
    def command(self, *args):
        parser = argparse.ArgumentParser()
        add_lab_parser(parser.add_subparsers(required=True))
        return run_lab_command(parser.parse_args(["lab", *args]))

    def test_bundled_cases_and_advanced_commands(self):
        self.assertEqual(len(self.command("list")), 15)
        run = self.command("run", "score-ties", "--top-k", "5", "--bootstrap", "20", "--seed", "7")
        self.assertEqual(run["methods"][0]["top_k"]["k"], 5)
        self.assertEqual(run["paired_bootstrap"]["replicates"], 20)
        self.assertEqual(self.command("calibrate", "score-ties", "--bins", "5")["bin_count"], 5)
        selected = self.command("choose", "score-ties", "--min-recall", "0.2", "--max-fp", "10")
        self.assertEqual(len(selected["methods"]), len(run["methods"]))
        self.assertEqual(len(self.command("audit", "score-ties")["fingerprint_sha256"]), 64)

    def test_cli_saves_utf8_report_without_overwriting(self):
        with TemporaryDirectory() as directory:
            report = Path(directory) / "comparison.json"
            args = [sys.executable, "-m", "omicsbench", "lab", "run", "group-reversal"]
            stdout = subprocess.run(args, capture_output=True, check=True).stdout
            saved = subprocess.run([*args, "--json", str(report)], capture_output=True, check=True)
            self.assertEqual(saved.stdout, b"")
            self.assertEqual(report.read_bytes(), stdout.replace(b"\r\n", b"\n"))

            duplicate = subprocess.run([*args, "--json", str(report)], capture_output=True)
            self.assertEqual(duplicate.returncode, 1)
            self.assertEqual(report.read_bytes(), stdout.replace(b"\r\n", b"\n"))

    def test_exported_tables_round_trip_through_all_tools(self):
        with TemporaryDirectory() as directory:
            folder = Path(directory)
            archive = folder / "case.zip"
            self.command("export", "group-reversal", "--tables", str(archive))
            with ZipFile(archive) as tables:
                manifest = json.loads(tables.read("manifest.json"))
                files = [manifest["truth"], manifest["groups"], *manifest["methods"].values()]
                for name in files:
                    path = folder / name
                    path.parent.mkdir(parents=True, exist_ok=True)
                    path.write_bytes(tables.read(name))
            inputs = ["--truth", str(folder / manifest["truth"]), "--groups", str(folder / manifest["groups"])]
            for name, path in manifest["methods"].items():
                inputs.extend(["--method", f"{name}={folder / path}"])
            csv_report = self.command("score", *inputs)
            case_report = self.command("run", "group-reversal")
            self.assertEqual(csv_report["methods"], case_report["methods"])
            self.assertEqual(self.command("audit", *inputs)["fingerprint_sha256"],
                             self.command("audit", "group-reversal")["fingerprint_sha256"])
            self.assertEqual(len(self.command("calibrate", *inputs)["methods"]), 2)
            self.assertEqual(len(self.command("choose", *inputs)["methods"]), 2)
            (folder / manifest["groups"]).write_text("feature_id,group\nunknown,A\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "groups CSV: missing feature IDs"):
                self.command("score", *inputs)

    def test_disallow_mixing_bundled_and_local_source(self):
        with self.assertRaisesRegex(ValueError, "Choose a bundled case or local CSV tables"):
            self.command("audit", "score-ties", "--groups", "groups.csv")
