import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

from omicsbench.evidence import create_evidence_crate, replay_evidence_crate, verify_evidence_crate
from omicsbench.evaluate import evaluate_matrix, evaluate_suite, evaluation_fingerprint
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
        with self.assertRaisesRegex(ValueError, "complete single-method"):
            replay_evidence_crate(self.collection, evidence)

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
        result = self.run_replay(evidence)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(result.stdout)["evaluation"]["status"], "fail")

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
        with self.assertRaisesRegex(ValueError, "complete single-method"):
            replay_evidence_crate(self.collection, evidence)

    def run_replay(self, evidence, *options, collection=None):
        collection = collection or self.collection
        return subprocess.run(
            [sys.executable, "-m", "omicsbench", "--root", str(collection), "evidence", "replay", str(evidence), *options],
            check=False, capture_output=True, text=True,
        )

    def make_synthetic_archive(self):
        fixture = self.collection / "datasets/singlecell/singlecell-001/expected/cell-labels.tsv"
        raw = fixture.read_bytes()
        header, data = raw.split(b"\n", 1)
        result = self.results / "native.tsv"
        result.write_bytes(header.replace(b"cell_id", b"Barcode").replace(b"label", b"Group") + b"\n" + data)
        (self.results / "method.json").write_text(
            '{"schema_version":"1.0","name":"synthetic example","version":"1"}', encoding="utf-8",
        )
        create_result_manifest(
            self.collection, self.results, ["singlecell-001=native.tsv"],
            ["singlecell-001:cell_id=Barcode", "singlecell-001:label=Group"],
        )
        source = evaluate_suite(self.collection, self.results, ["singlecell-001"])
        self.assertEqual(source["summary"]["status"], "pass")
        evidence = self.root / "synthetic.zip"
        create_evidence_crate(source, evidence)
        return evidence, source["run_fingerprint"]

    def repack(self, source, *, omit=(), report_change=None):
        """Create a related archive with an internally consistent checksum list."""
        with zipfile.ZipFile(source) as archive:
            members = {
                name: archive.read(name) for name in archive.namelist()
                if name not in omit and name != "checksums.sha256"
            }
        if report_change is not None:
            report = json.loads(members["report.json"])
            report_change(report)
            members["report.json"] = json.dumps(report).encode("utf-8")
        lines = [f"{hashlib.sha256(data).hexdigest()}  {name}\n" for name, data in members.items()]
        members["checksums.sha256"] = "".join(lines).encode("utf-8")
        target = source.with_name("repacked.zip")
        with zipfile.ZipFile(target, "w") as archive:
            for name, data in members.items():
                archive.writestr(name, data)
        return target

    def test_cli_replays_archives_with_or_without_the_derived_index(self):
        evidence, fingerprint = self.make_synthetic_archive()
        original = self.repack(evidence, omit={"inputs/results.json", "inputs/method.json"})
        for archive in (evidence, original):
            with self.subTest(archive=archive):
                replay = self.run_replay(archive)
                self.assertEqual(replay.returncode, 0, replay.stderr)
                receipt = json.loads(replay.stdout)
                self.assertEqual(receipt["status"], "pass")
                self.assertEqual(receipt["replayed_run_fingerprint"], fingerprint)
                self.assertEqual(set(receipt["matches"].values()), {True})

    def test_cli_detects_recorded_metric_disagreement_after_valid_checksums(self):
        evidence, _ = self.make_synthetic_archive()

        def change_metric(report):
            report["results"][0]["details"]["metrics"]["purity"] = 0.5

        changed = self.repack(evidence, report_change=change_metric)
        self.assertEqual(verify_evidence_crate(changed)["status"], "pass")
        replay = self.run_replay(changed)
        self.assertEqual(replay.returncode, 2, replay.stderr)
        receipt = json.loads(replay.stdout)
        self.assertEqual(receipt["status"], "mismatch")
        self.assertEqual(receipt["matches"], {"run_fingerprint": True, "summary": True, "benchmark_metrics": False})

    def test_cli_rejects_an_archive_for_a_different_package_version(self):
        evidence, _ = self.make_synthetic_archive()
        changed = self.repack(evidence, report_change=lambda report: report.update(package_version="1.0.0"))
        replay = self.run_replay(changed)
        self.assertEqual(replay.returncode, 1)
        self.assertIn("replay requires OpenOmicsBench 1.0.0", replay.stderr)

    def archive_for_other_version(self):
        evidence, _ = self.make_synthetic_archive()

        def use_earlier_version(report):
            report["package_version"] = "14.0.0"
            report["run_fingerprint"] = evaluation_fingerprint(
                report["results"], report["method"], package_version=report["package_version"],
            )

        return self.repack(evidence, report_change=use_earlier_version)

    def test_cross_version_comparison_preserves_both_native_fingerprints(self):
        archive = self.archive_for_other_version()
        result = self.run_replay(archive, "--compare-versions")
        self.assertEqual(result.returncode, 0, result.stderr)
        receipt = json.loads(result.stdout)
        self.assertEqual(receipt["comparison_mode"], "cross_version")
        self.assertEqual(receipt["recorded_package_version"], "14.0.0")
        self.assertNotEqual(receipt["package_version"], receipt["recorded_package_version"])
        self.assertNotEqual(receipt["recorded_run_fingerprint"], receipt["replayed_run_fingerprint"])
        self.assertEqual(receipt["fingerprint_at_recorded_version"], receipt["recorded_run_fingerprint"])
        self.assertEqual(receipt["matches"], {
            "fingerprint_at_recorded_version": True, "summary": True, "benchmark_metrics": True,
        })

    def test_cross_version_comparison_detects_a_changed_benchmark_manifest(self):
        archive = self.archive_for_other_version()
        relative = Path("datasets/singlecell/singlecell-001")
        alternate = self.root / "alternate"
        shutil.copytree(self.collection / relative, alternate / relative)
        manifest = alternate / relative / "manifest.json"
        manifest.write_bytes(manifest.read_bytes() + b"\n")
        result = self.run_replay(archive, "--compare-versions", collection=alternate)
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertEqual(json.loads(result.stdout)["matches"], {
            "fingerprint_at_recorded_version": False, "summary": True, "benchmark_metrics": True,
        })

    def test_cross_version_comparison_checks_the_archived_fingerprint_fields(self):
        archive = self.archive_for_other_version()

        def change_archived_assay(report):
            report["results"][0]["assay"] = "other_assay"

        changed = self.repack(archive, report_change=change_archived_assay)
        result = self.run_replay(changed, "--compare-versions")
        self.assertEqual(result.returncode, 1)
        self.assertIn("recorded fingerprint does not match the archived evaluation fields", result.stderr)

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
