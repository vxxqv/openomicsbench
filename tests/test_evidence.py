import json
import shutil
import subprocess
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

from omicsbench.evidence import create_evidence_crate, verify_evidence_crate
from omicsbench.evaluate import evaluate_matrix, evaluate_suite
from omicsbench.results import create_result_manifest


class EvidenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.collection = Path(__file__).resolve().parents[1]
        cls.effects = cls.collection / "datasets/rnaseq/rnaseq-002/expected/reference-effects.tsv.gz"

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.results = self.root / "results"
        self.results.mkdir()
        shutil.copyfile(self.effects, self.results / "rnaseq-002.tsv.gz")

    def tearDown(self):
        self.temp.cleanup()

    def test_crate_is_deterministic_and_verifiable(self):
        report = evaluate_suite(self.collection, self.results, ["rnaseq-002"])
        first = self.root / "first.zip"
        second = self.root / "second.zip"
        created = create_evidence_crate(report, first)
        create_evidence_crate(report, second)
        self.assertEqual(first.read_bytes(), second.read_bytes())
        verified = verify_evidence_crate(first)
        self.assertEqual(verified["status"], "pass")
        self.assertEqual(created["sha256"], verified["sha256"])
        self.assertEqual(created["inputs"], 1)
        self.assertEqual(verified["inputs"], 1)
        extracted = self.root / "extracted"
        with zipfile.ZipFile(first) as archive:
            self.assertIn("ro-crate-metadata.json", archive.namelist())
            self.assertIn("inputs/rnaseq-002.tsv.gz", archive.namelist())
            self.assertNotIn(str(self.root), archive.read("report.json").decode("utf-8"))
            self.assertNotIn("results.json", archive.namelist())
            archive.extractall(extracted)
        replayed = evaluate_suite(self.collection, extracted / "inputs", ["rnaseq-002"])
        self.assertEqual(report["run_fingerprint"], replayed["run_fingerprint"])
        self.assertEqual(report["summary"], replayed["summary"])

    def test_cli_replays_indexed_subset_with_custom_columns_and_method(self):
        selected = ["singlecell-001", "rnaseq-002"]
        labels = self.collection / "datasets/singlecell/singlecell-001/expected/cell-labels.tsv"
        native = self.results / "pipeline-output" / "clusters.tsv"
        native.parent.mkdir()
        lines = labels.read_text(encoding="utf-8").splitlines()
        native.write_text("\n".join(["Barcode\tGroup\tbatch", *lines[1:]]) + "\n", encoding="utf-8", newline="\n")
        shutil.copyfile(self.effects, self.results / "unselected.tsv.gz")
        create_result_manifest(
            self.collection, self.results,
            ["singlecell-001=pipeline-output/clusters.tsv", "rnaseq-002=rnaseq-002.tsv.gz", "rnaseq-005=unselected.tsv.gz"],
            ["singlecell-001:cell_id=Barcode", "singlecell-001:label=Group"],
        )
        method = {"schema_version": "1.0", "name": "synthetic example", "version": "1", "parameters": {"window": 5}}
        (self.results / "method.json").write_text(json.dumps(method), encoding="utf-8")
        source = evaluate_suite(self.collection, self.results, selected)
        self.assertEqual(source["summary"]["status"], "pass")
        evidence = self.root / "subset.zip"
        created = create_evidence_crate(source, evidence)
        self.assertEqual(created["inputs"], 2)
        self.assertEqual(verify_evidence_crate(evidence)["inputs"], 2)

        extracted = self.root / "extracted"
        with zipfile.ZipFile(evidence) as archive:
            for name in ("results.json", "method.json"):
                self.assertEqual(archive.read(name), (self.results / name).read_bytes())
            self.assertEqual(archive.read("inputs/method.json"), archive.read("method.json"))
            replay_manifest = json.loads(archive.read("inputs/results.json"))
            self.assertEqual({item["benchmark_id"] for item in replay_manifest["results"]}, set(selected))
            self.assertNotIn("inputs/rnaseq-005.tsv.gz", archive.namelist())
            archive.extractall(extracted)

        result = subprocess.run(
            [sys.executable, "-m", "omicsbench", "--root", str(self.collection), "suite", "evaluate",
             str(extracted / "inputs"), "--id", selected[0], "--id", selected[1]],
            check=False, capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        replayed = json.loads(result.stdout)
        self.assertEqual(source["run_fingerprint"], replayed["run_fingerprint"])
        self.assertEqual(source["summary"], replayed["summary"])

    def test_missing_input_does_not_claim_a_complete_replay(self):
        report = evaluate_suite(self.collection, self.results, ["rnaseq-002", "singlecell-001"])
        evidence = self.root / "incomplete.zip"
        create_evidence_crate(report, evidence)
        self.assertEqual(report["summary"]["status"], "fail")
        self.assertEqual(verify_evidence_crate(evidence)["status"], "pass")
        with zipfile.ZipFile(evidence) as archive:
            self.assertNotIn("inputs/results.json", archive.namelist())

    def test_complete_failed_result_can_be_replayed(self):
        labels = self.collection / "datasets/singlecell/singlecell-001/expected/cell-labels.tsv"
        cells = [line.split("\t")[0] for line in labels.read_text(encoding="utf-8").splitlines()[1:]]
        (self.results / "singlecell-001.cells.tsv").write_text(
            "cell_id\tlabel\n" + "".join(f"{cell}\tmerged\n" for cell in cells), encoding="utf-8",
        )
        ids = ["singlecell-001"]
        report = evaluate_suite(self.collection, self.results, ids)
        self.assertEqual(report["summary"]["status"], "fail")
        evidence = self.root / "failed.zip"
        create_evidence_crate(report, evidence)
        extracted = self.root / "failed"
        with zipfile.ZipFile(evidence) as archive:
            archive.extractall(extracted)
        replayed = evaluate_suite(self.collection, extracted / "inputs", ids)
        self.assertEqual(replayed["run_fingerprint"], report["run_fingerprint"])
        self.assertEqual(replayed["summary"], report["summary"])

    def test_matrix_evidence_keeps_its_existing_layout(self):
        second = self.root / "second-results"
        second.mkdir()
        shutil.copyfile(self.effects, second / "rnaseq-002.tsv.gz")
        report = evaluate_matrix(self.collection, [("first", self.results), ("second", second)], ["rnaseq-002"])
        evidence = self.root / "matrix.zip"
        create_evidence_crate(report, evidence)
        self.assertEqual(verify_evidence_crate(evidence)["inputs"], 2)
        with zipfile.ZipFile(evidence) as archive:
            self.assertNotIn("inputs/results.json", archive.namelist())

    def test_changed_result_cannot_be_added_as_replay_evidence(self):
        report = evaluate_suite(self.collection, self.results, ["rnaseq-002"])
        result = self.results / "rnaseq-002.tsv.gz"
        result.write_bytes(result.read_bytes() + b"changed")
        evidence = self.root / "changed.zip"
        with self.assertRaisesRegex(ValueError, "SHA-256 differs from the evaluated result"):
            create_evidence_crate(report, evidence)
        self.assertFalse(evidence.exists())

    def test_tampered_crate_fails_verification(self):
        report = evaluate_suite(self.collection, self.results, ["rnaseq-002"])
        original = self.root / "original.zip"
        changed = self.root / "changed.zip"
        create_evidence_crate(report, original)
        with zipfile.ZipFile(original) as source, zipfile.ZipFile(changed, "w") as target:
            for name in source.namelist():
                data = source.read(name)
                if name == "inputs/results.json":
                    data += b"changed"
                target.writestr(name, data)
        with self.assertRaisesRegex(ValueError, "checksum mismatch"):
            verify_evidence_crate(changed)

    def test_cli_creates_and_verifies_evidence(self):
        archive = self.root / "evidence.zip"
        created = subprocess.run(
            [
                sys.executable, "-m", "omicsbench", "--root", str(self.collection), "suite", "evaluate", str(self.results),
                "--id", "rnaseq-002", "--evidence", str(archive),
            ],
            capture_output=True,
            text=True,
        )
        self.assertEqual(created.returncode, 0, created.stderr)
        self.assertTrue(archive.is_file())
        verified = subprocess.run(
            [sys.executable, "-m", "omicsbench", "evidence", "verify", str(archive)],
            capture_output=True,
            text=True,
        )
        self.assertEqual(verified.returncode, 0, verified.stderr)
        self.assertIn('"status": "pass"', verified.stdout)


if __name__ == "__main__":
    unittest.main()
