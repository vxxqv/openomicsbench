"""Deterministic, verifiable evidence crates for multi-assay evaluations."""
from __future__ import annotations

import copy
import hashlib
import json
import os
import re
import shutil
import zipfile
from pathlib import Path, PurePosixPath
from tempfile import TemporaryDirectory

from . import __version__
from .evaluate import EVALUATION_FINGERPRINT, evaluate_suite, evaluation_fingerprint
from .results import MANIFEST_NAME, RESULT_SUFFIXES, ResultEntry, ResultManifest, result_suffix
from .suite import csv_report, html_report


ZIP_TIME = (1980, 1, 1, 0, 0, 0)
SAFE_METHOD = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,63}$")
REQUIRED = {"report.json", "report.csv", "report.html", "ro-crate-metadata.json", "checksums.sha256"}
REPLAY_MANIFEST = f"inputs/{MANIFEST_NAME}"
REPLAY_METHOD = "inputs/method.json"
REPLAY_METADATA = {REPLAY_MANIFEST, REPLAY_METHOD}
REPLAY_SUFFIXES = {suffix for suffixes in RESULT_SUFFIXES.values() for suffix in suffixes}


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _safe_name(name: str) -> str:
    path = PurePosixPath(name)
    if not name or path.is_absolute() or ".." in path.parts or "\\" in name or ":" in name or str(path) != name:
        raise ValueError(f"unsafe evidence path: {name}")
    return name


def _add_source(files: dict[str, bytes], archive_name: str, source: Path) -> None:
    name = _safe_name(archive_name)
    if name in files:
        raise ValueError(f"duplicate evidence path: {name}")
    path = Path(source)
    if not path.is_file():
        raise ValueError(f"{path}: evidence input is missing")
    files[name] = path.read_bytes()


def _portable_report(report: dict) -> tuple[dict, dict[str, bytes]]:
    if report.get("operation") not in {"evaluate", "evaluate_matrix"}:
        raise ValueError("evidence crates require an evaluate or evaluate_matrix report")
    portable = copy.deepcopy(report)
    portable.pop("reports", None)
    files: dict[str, bytes] = {}
    for item in portable.get("results", []):
        source_value = item.get("input")
        if not source_value:
            continue
        source = Path(source_value)
        method = item.get("method")
        prefix = f"inputs/{method}" if method else "inputs"
        if method and not SAFE_METHOD.fullmatch(method):
            raise ValueError(f"invalid method name in report: {method}")
        identifier = item.get("id")
        if not isinstance(identifier, str) or not SAFE_METHOD.fullmatch(identifier):
            raise ValueError("evaluation result has an invalid benchmark ID")
        archive_name = f"{prefix}/{identifier}{result_suffix(source)}"
        if archive_name not in files:
            _add_source(files, archive_name, source)
        item["input"] = archive_name
        details = item.get("details")
        if isinstance(details, dict) and details.get("input"):
            details["input"] = archive_name

    if portable.get("operation") == "evaluate":
        portable["results_directory"] = "inputs"
        workspace = portable.get("workspace")
        if workspace:
            _add_source(files, "workspace.json", Path(workspace["path"]))
            if _sha256(files["workspace.json"]) != workspace["manifest_sha256"]:
                raise ValueError("workspace manifest changed after grading")
            workspace["path"] = "workspace.json"
        manifest = portable.get("result_manifest")
        if manifest:
            _add_source(files, "results.json", Path(manifest["path"]))
            manifest["path"] = "results.json"
        receipt = portable.get("method")
        if receipt:
            source = Path(receipt["path"])
            archive_name = "method.json"
            _add_source(files, archive_name, source)
            receipt["path"] = archive_name
    else:
        for leader in portable.get("leaderboard", []):
            name = leader["name"]
            leader["results_directory"] = f"inputs/{name}"
            receipt = leader.get("receipt")
            if receipt:
                archive_name = f"methods/{name}/method.json"
                _add_source(files, archive_name, Path(receipt["path"]))
                receipt["path"] = archive_name
            manifest = leader.get("result_manifest")
            if manifest:
                archive_name = f"methods/{name}/results.json"
                _add_source(files, archive_name, Path(manifest["path"]))
                manifest["path"] = archive_name
    return portable, files


def _replay_manifest(report: dict) -> ResultManifest | None:
    results = report.get("results")
    if report["operation"] != "evaluate" or not results or any(
        not isinstance(item, dict)
        or not isinstance(item.get("input"), str)
        or not item["input"]
        or not item.get("input_sha256")
        or not isinstance(item.get("input_contract"), dict)
        or "columns" not in item["input_contract"]
        for item in results
    ):
        return None
    entries = [
        ResultEntry(
            benchmark_id=item["id"],
            path=PurePosixPath(item["input"]).relative_to("inputs").as_posix(),
            sha256=item["input_sha256"],
            columns=item["input_contract"]["columns"],
        )
        for item in results
    ]
    return ResultManifest(schema_version="1.0", results=entries)


def _check_replay_hashes(report: dict, manifest: ResultManifest, checksums: dict[str, str]) -> None:
    for entry in manifest.results:
        name = f"inputs/{entry.path}"
        if checksums.get(name) != entry.sha256:
            raise ValueError(f"{name}: SHA-256 differs from the evaluated result")
    producer_manifest = report.get("result_manifest")
    if producer_manifest:
        checksum = producer_manifest.get("sha256")
        if not checksum or checksums.get(MANIFEST_NAME) != checksum:
            raise ValueError("producer result manifest SHA-256 differs from the evaluation")
    receipt = report.get("method")
    if receipt:
        checksum = receipt.get("sha256")
        if not checksum or checksums.get("method.json") != checksum or checksums.get(REPLAY_METHOD) != checksum:
            raise ValueError("replay method receipt SHA-256 differs from the evaluation")
    elif REPLAY_METHOD in checksums:
        raise ValueError("replay method receipt is absent from the evaluation")


def _media_type(name: str) -> str:
    lower = name.lower()
    if lower.endswith(".json"):
        return "application/json"
    if lower.endswith(".csv"):
        return "text/csv"
    if lower.endswith(".html"):
        return "text/html"
    if lower.endswith(".vcf") or lower.endswith(".vcf.gz"):
        return "text/vcf"
    if lower.endswith((".bed", ".bed.gz", ".narrowpeak", ".narrowpeak.gz")):
        return "text/plain"
    if lower.endswith((".kraken", ".kraken.gz")):
        return "text/plain"
    if lower.endswith(".tsv") or lower.endswith(".tsv.gz"):
        return "text/tab-separated-values"
    return "application/octet-stream"


def _crate_metadata(files: dict[str, bytes], report: dict) -> bytes:
    parts = [
        {"@id": "ro-crate-metadata.json", "@type": "CreativeWork", "about": {"@id": "./"}, "conformsTo": {"@id": "https://w3id.org/ro/crate/1.3"}},
        {
            "@id": "./",
            "@type": "Dataset",
            "name": "OpenOmicsBench evaluation evidence",
            "description": "Portable reports and exact submitted result files for an OpenOmicsBench evaluation.",
            "license": {"@id": "https://spdx.org/licenses/Apache-2.0"},
            "hasPart": [{"@id": name} for name in sorted(files)],
            "mentions": {"@id": "#openomicsbench"},
        },
        {
            "@id": "#openomicsbench",
            "@type": "SoftwareApplication",
            "name": "OpenOmicsBench",
            "softwareVersion": __version__,
            "url": "https://github.com/vxxqv/openomicsbench",
        },
    ]
    for name, data in sorted(files.items()):
        parts.append({
            "@id": name,
            "@type": "File",
            "name": Path(name).name,
            "encodingFormat": _media_type(name),
            "contentSize": str(len(data)),
            "identifier": f"sha256:{_sha256(data)}",
        })
    metadata = {"@context": "https://w3id.org/ro/crate/1.3/context", "@graph": parts}
    return (json.dumps(metadata, indent=2, ensure_ascii=False) + "\n").encode("utf-8")


def _zip_info(name: str) -> zipfile.ZipInfo:
    info = zipfile.ZipInfo(_safe_name(name), ZIP_TIME)
    info.compress_type = zipfile.ZIP_DEFLATED
    info.external_attr = 0o100644 << 16
    info.create_system = 3
    return info


def create_evidence_crate(report: dict, output: Path, force: bool = False) -> dict:
    output = Path(output)
    if output.suffix.lower() != ".zip":
        raise ValueError("evidence output must end in .zip")
    if output.exists() and not force:
        raise ValueError(f"{output}: output already exists; use --force to replace it")
    portable, files = _portable_report(report)
    replay = _replay_manifest(portable)
    if replay is not None:
        if REPLAY_METADATA.intersection(files):
            raise ValueError("a submitted result collides with replay metadata")
        files[REPLAY_MANIFEST] = (replay.model_dump_json(indent=2) + "\n").encode("utf-8")
        if "method.json" in files:
            files[REPLAY_METHOD] = files["method.json"]
    files["report.json"] = (json.dumps(portable, indent=2, allow_nan=False) + "\n").encode("utf-8")
    files["report.csv"] = csv_report(portable).encode("utf-8")
    files["report.html"] = html_report(portable).encode("utf-8")
    files["ro-crate-metadata.json"] = _crate_metadata(files, portable)
    checksums = {name: _sha256(data) for name, data in sorted(files.items())}
    if replay is not None:
        _check_replay_hashes(portable, replay, checksums)
    checksum_lines = [f"{checksum}  {name}" for name, checksum in checksums.items()]
    files["checksums.sha256"] = ("\n".join(checksum_lines) + "\n").encode("utf-8")
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_name(output.name + ".tmp")
    try:
        with zipfile.ZipFile(temporary, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
            for name, data in sorted(files.items()):
                archive.writestr(_zip_info(name), data, compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
        os.replace(temporary, output)
    finally:
        temporary.unlink(missing_ok=True)
    data = output.read_bytes()
    return {
        "path": str(output),
        "files": len(files),
        "inputs": sum(name.startswith("inputs/") and name not in REPLAY_METADATA for name in files),
        "bytes": len(data),
        "sha256": _sha256(data),
        "format": "RO-Crate 1.3 compatible ZIP",
    }


def _read_json(archive: zipfile.ZipFile, name: str) -> dict:
    try:
        value = json.loads(archive.read(name).decode("utf-8"))
    except (KeyError, UnicodeDecodeError, json.JSONDecodeError) as error:
        raise ValueError(f"{name}: invalid JSON: {error}") from None
    if not isinstance(value, dict):
        raise ValueError(f"{name}: expected a JSON object")
    return value


def _verify_members(archive: zipfile.ZipFile, path: Path) -> tuple[dict, dict[str, str]]:
    names = archive.namelist()
    if len(names) != len(set(names)):
        raise ValueError(f"{path}: duplicate ZIP members")
    for info in archive.infolist():
        _safe_name(info.filename)
        mode = (info.external_attr >> 16) & 0o170000
        if info.is_dir() or mode == 0o120000:
            raise ValueError(f"{path}: directories and symbolic links are not allowed: {info.filename}")
    missing = sorted(REQUIRED - set(names))
    if missing:
        raise ValueError(f"{path}: missing required evidence files: {', '.join(missing)}")
    try:
        lines = archive.read("checksums.sha256").decode("utf-8").splitlines()
    except UnicodeDecodeError as error:
        raise ValueError(f"{path}: checksums.sha256 is not UTF-8") from error
    expected = {}
    for line_number, line in enumerate(lines, start=1):
        parts = line.split("  ", 1)
        if len(parts) != 2 or not re.fullmatch(r"[0-9a-f]{64}", parts[0]):
            raise ValueError(f"{path}: invalid checksum line {line_number}")
        name = _safe_name(parts[1])
        if name in expected:
            raise ValueError(f"{path}: duplicate checksum entry {name}")
        expected[name] = parts[0]
    members = set(names) - {"checksums.sha256"}
    if set(expected) != members:
        raise ValueError(f"{path}: checksum inventory does not match ZIP members")
    for name, checksum in expected.items():
        try:
            with archive.open(name) as entry:
                actual = hashlib.file_digest(entry, "sha256").hexdigest()
        except (zipfile.BadZipFile, RuntimeError) as error:
            raise ValueError(f"{path}: unreadable member {name}: {error}") from None
        if actual != checksum:
            raise ValueError(f"{path}: checksum mismatch for {name}")
    report = _read_json(archive, "report.json")
    if report.get("operation") not in {"evaluate", "evaluate_matrix"} or not isinstance(report.get("results"), list):
        raise ValueError(f"{path}: unsupported evaluation report")
    if REPLAY_MANIFEST in members:
        replay = ResultManifest.model_validate(_read_json(archive, REPLAY_MANIFEST))
        if replay != _replay_manifest(report):
            raise ValueError(f"{path}: replay manifest differs from the evaluation report")
        _check_replay_hashes(report, replay, expected)
    workspace = report.get("workspace")
    if workspace:
        if workspace.get("path") != "workspace.json" or "workspace.json" not in names:
            raise ValueError(f"{path}: workspace manifest is missing")
        if _sha256(archive.read("workspace.json")) != workspace.get("manifest_sha256"):
            raise ValueError(f"{path}: workspace manifest hash differs from the report")
    metadata = _read_json(archive, "ro-crate-metadata.json")
    if metadata.get("@context") != "https://w3id.org/ro/crate/1.3/context" or not isinstance(metadata.get("@graph"), list):
        raise ValueError(f"{path}: invalid RO-Crate 1.3 metadata")
    identifiers = {entry.get("@id") for entry in metadata["@graph"] if isinstance(entry, dict)}
    if not {"./", "ro-crate-metadata.json"}.issubset(identifiers):
        raise ValueError(f"{path}: RO-Crate root entities are missing")
    return report, expected


def _open_archive(path: Path) -> zipfile.ZipFile:
    try:
        return zipfile.ZipFile(path, "r")
    except (OSError, zipfile.BadZipFile) as error:
        raise ValueError(f"{path}: invalid evidence ZIP: {error}") from None


def verify_evidence_crate(path: Path) -> dict:
    path = Path(path)
    with _open_archive(path) as archive:
        report, _ = _verify_members(archive, path)
        names = archive.namelist()
    data = path.read_bytes()
    return {
        "status": "pass",
        "path": str(path),
        "operation": report["operation"],
        "files": len(names),
        "inputs": sum(name.startswith("inputs/") and name not in REPLAY_METADATA for name in names),
        "bytes": len(data),
        "sha256": _sha256(data),
        "ro_crate": "1.3",
    }


def _evaluated_metrics(report: dict) -> list[tuple]:
    outcome = []
    for item in report["results"]:
        details = item.get("details", {})
        if not isinstance(details, dict):
            raise ValueError("evaluation result details must be a JSON object")
        outcome.append((item["id"], item["status"], details.get("metrics")))
    return outcome


def replay_evidence_crate(root: Path, path: Path, *, compare_versions: bool = False) -> dict:
    """Re-evaluate a complete single-method crate from its verified result bytes."""
    path = Path(path)
    with _open_archive(path) as archive, TemporaryDirectory(prefix="omicsbench-replay-") as temporary:
        saved, checksums = _verify_members(archive, path)
        manifest = _replay_manifest(saved)
        if manifest is None:
            raise ValueError(f"{path}: replay requires a complete single-method evaluation")
        version = saved.get("package_version")
        if not isinstance(version, str) or not version.strip():
            raise ValueError(f"{path}: missing or invalid recorded OpenOmicsBench version")
        cross_version = version != __version__
        if cross_version and not compare_versions:
            raise ValueError(f"{path}: replay requires OpenOmicsBench {version}, but this version is {__version__}")
        if saved.get("fingerprint_contract") != EVALUATION_FINGERPRINT:
            raise ValueError(f"{path}: unrecognized evaluation fingerprint contract")
        fingerprint = saved.get("run_fingerprint")
        if not isinstance(fingerprint, str) or not re.fullmatch(r"sha256:[0-9a-f]{64}", fingerprint):
            raise ValueError(f"{path}: missing or invalid evaluation fingerprint")
        selection = saved.get("selection")
        ids = selection.get("ids") if isinstance(selection, dict) else None
        if not isinstance(ids, list) or any(not isinstance(value, str) for value in ids):
            raise ValueError(f"{path}: missing or invalid benchmark selection")

        directory = Path(temporary)
        staged = []
        for index, entry in enumerate(manifest.results):
            name = f"inputs/{entry.path}"
            if checksums.get(name) != entry.sha256:
                raise ValueError(f"{name}: SHA-256 differs from the evaluated result")
            suffix = result_suffix(entry.path)
            if suffix not in REPLAY_SUFFIXES:
                raise ValueError(f"{name}: unsupported result extension for replay")
            filename = f"benchmark-{index}{suffix}"
            with archive.open(name) as source, (directory / filename).open("wb") as target:
                shutil.copyfileobj(source, target)
            staged.append(entry.model_copy(update={"path": filename}))
        method = saved.get("method")
        if method is not None or "method.json" in checksums:
            method_hash = method.get("sha256") if isinstance(method, dict) else None
            if not method_hash or checksums.get("method.json") != method_hash:
                raise ValueError(f"{path}: saved method receipt SHA-256 differs from the evaluation")
            (directory / "method.json").write_bytes(archive.read("method.json"))
        index = ResultManifest(schema_version="1.0", results=staged)
        (directory / MANIFEST_NAME).write_text(index.model_dump_json(indent=2) + "\n", encoding="utf-8")
        replayed = evaluate_suite(root, directory, ids, detail_limit=0)

    matched = {
        "summary": replayed["summary"] == saved.get("summary"),
        "benchmark_metrics": _evaluated_metrics(replayed) == _evaluated_metrics(saved),
    }
    comparison = {"comparison_mode": "same_version"}
    if cross_version:
        archived = evaluation_fingerprint(saved["results"], saved.get("method"), package_version=version)
        if archived != fingerprint:
            raise ValueError(f"{path}: recorded fingerprint does not match the archived evaluation fields")
        comparable = evaluation_fingerprint(replayed["results"], replayed["method"], package_version=version)
        matched["fingerprint_at_recorded_version"] = comparable == fingerprint
        comparison = {"comparison_mode": "cross_version", "fingerprint_at_recorded_version": comparable}
    else:
        matched["run_fingerprint"] = replayed["run_fingerprint"] == fingerprint
    return {
        "status": "pass" if all(matched.values()) else "mismatch",
        "operation": "replay_evidence",
        "path": str(path),
        "package_version": __version__,
        "recorded_package_version": version,
        "recorded_run_fingerprint": fingerprint,
        "replayed_run_fingerprint": replayed["run_fingerprint"],
        "matches": matched,
        "evaluation": replayed["summary"],
        **comparison,
    }
