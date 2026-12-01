"""Exercise the served OpenOmicsBench demos in Chromium."""

from contextlib import ExitStack
from functools import partial
from hashlib import sha256
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from threading import Thread
import unittest
from urllib.parse import parse_qs, urlsplit

from playwright.sync_api import expect, sync_playwright


REPO = Path(__file__).resolve().parents[1]
WIDTH = 320
HEIGHT = 820
INPUTS = {
    "Reference IDs": "local-a\nlocal-b\nlocal-c",
    "Method A result IDs": "local-a\nextra-a",
    "Method B result IDs": "local-b\nlocal-c",
}


class QuietHandler(SimpleHTTPRequestHandler):
    def log_message(self, *_args):
        pass


class FirstUseTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        stack = ExitStack()
        cls.addClassCleanup(stack.close)
        root = Path(stack.enter_context(TemporaryDirectory()))
        pages = root / "openomicsbench"
        shutil.copytree(REPO / "site", pages)
        for builder in ("build_abundance_demo.py", "build_benchmark_lab.py"):
            subprocess.run(
                [sys.executable, "-B", str(REPO / "scripts" / builder), str(pages)],
                check=True,
                env={**os.environ, "PYTHONPATH": str(REPO / "src")},
            )
        handler = partial(QuietHandler, directory=str(root))
        server = stack.enter_context(ThreadingHTTPServer(("127.0.0.1", 0), handler))
        Thread(target=server.serve_forever, daemon=True).start()
        stack.callback(server.shutdown)
        cls.origin = f"http://127.0.0.1:{server.server_port}"
        cls.base = cls.origin + "/openomicsbench/"
        cls.browser = stack.enter_context(sync_playwright()).chromium.launch()
        stack.callback(cls.browser.close)

    def new_context(self, colors="none"):
        context = self.browser.new_context(
            viewport={"width": WIDTH, "height": HEIGHT},
            forced_colors=colors,
            reduced_motion="reduce",
        )
        self.addCleanup(context.close)
        context.set_default_timeout(10_000)

        # This suite serves the repository's site without optional production analytics.
        def local_only(route):
            if route.request.url.startswith(self.origin + "/"):
                route.continue_()
            else:
                route.abort()

        context.route("**/*", local_only)
        return context

    def test_benchmark_lab_search_threshold_shortlist_and_export(self):
        page = self.new_context().new_page()
        page_errors = []
        page.on("pageerror", lambda error: page_errors.append(str(error)))
        page.goto(self.base + "lab.html?case=group-reversal&threshold=0.65&k=7")
        expect(page.get_by_text("15 synthetic datasets", exact=True)).to_be_visible()
        expect(page.get_by_role("heading", name="Pooled tie, opposite group winners")).to_be_visible()
        expect(page.get_by_label("Exact call threshold")).to_have_value("0.65")
        expect(page.get_by_label("Shortlist size")).to_have_value("7")
        search = page.get_by_role("searchbox", name="Search cases")
        search.fill("shortlist boundary")
        page.get_by_role("button", name="A tie at the shortlist boundary").press("Enter")
        expect(page.get_by_role("heading", name="A tie at the shortlist boundary")).to_be_visible()
        cutoff = page.get_by_label("Exact call threshold")
        cutoff.fill("0.75")
        cutoff.press("Tab")
        size = page.get_by_label("Shortlist size")
        size.fill("6")
        size.press("Tab")
        with page.expect_download() as download:
            page.get_by_role("button", name="Download comparison").press("Enter")
        report = json.loads(download.value.path().read_text(encoding="utf-8"))
        self.assertEqual(report["id"], "score-ties")
        self.assertEqual(report["threshold"], 0.75)
        self.assertEqual(len(report["methods"]), 2)
        for method in report["methods"]:
            self.assertEqual(method["at_threshold"]["threshold"], 0.75)
            self.assertEqual(method["top_k"]["k"], 6)
            self.assertLessEqual(method["top_k"]["min_precision"], method["top_k"]["expected_precision"])
        page.get_by_text("Advanced analysis tools", exact=True).press("Enter")
        page.get_by_label("Minimum recall").fill("0.25")
        page.get_by_label("Maximum false positives").fill("8")
        page.get_by_role("button", name="Use cutoff").first.press("Enter")
        expect(cutoff).to_be_focused()
        with page.expect_download() as calibration_file:
            page.get_by_role("button", name="Download reliability bins").press("Enter")
        calibration = json.loads(calibration_file.value.path().read_text(encoding="utf-8"))
        self.assertEqual(calibration["bin_count"], 5)
        self.assertTrue(all(len(method["bins"]) == 5 for method in calibration["methods"]))
        with page.expect_download() as audit_file:
            page.get_by_role("button", name="Download input audit").press("Enter")
        audit = json.loads(audit_file.value.path().read_text(encoding="utf-8"))
        self.assertEqual(len(audit["fingerprint_sha256"]), 64)
        with page.expect_download() as holdout_file:
            page.get_by_role("button", name="Download split and test report").press("Enter")
        split = json.loads(holdout_file.value.path().read_text(encoding="utf-8"))["split"]
        self.assertTrue(set(split["tune"]["feature_ids"]).isdisjoint(split["test"]["feature_ids"]))
        self.assertTrue(page.evaluate("document.documentElement.scrollWidth <= innerWidth + 1"))
        self.assertEqual(page_errors, [])

    def test_workbench_processes_local_files_and_exports_guard_receipt(self):
        page = self.new_context().new_page()
        page.goto(self.base + "workbench.html", wait_until="networkidle")
        requests = []
        page.on("request", lambda request: requests.append((request.method, request.url)))
        truth = "feature_id,is_signal\nprivate-fixture-A,1\nb,0\nc,1\nd,0\n"
        groups = "feature_id,group\nprivate-fixture-A,red\nb,red\nc,blue\nd,blue\n"
        scores = [
            "feature_id,score\nprivate-fixture-A,0.9\nb,0.3\nc,0.8\nd,0.2\n",
            "feature_id,score\nprivate-fixture-A,0.9\nb,0.3\nc,0.2\nd,0.1\n",
        ]
        page.locator("#truth-file").set_input_files({
            "name": "truth.csv", "mimeType": "text/csv", "buffer": truth.encode(),
        })
        page.locator("summary").filter(has_text="Groups CSV").click()
        page.locator("#groups-csv").fill(groups)
        for idx, values in enumerate(scores):
            page.locator("input[name='method-name']").nth(idx).fill(f"Method {idx + 1}")
            page.locator("textarea[name='method-csv']").nth(idx).fill(values)
        page.locator("#top-k").fill("2")
        page.locator("#run-comparison").click()
        expect(page.locator("#report-results")).to_be_visible()
        with page.expect_download() as saved:
            page.locator("#download-json").click()
        raw = saved.value.path().read_text(encoding="utf-8")
        receipt = json.loads(raw)
        self.assertEqual(receipt["feature_count"], 4)
        canonical = b'[["b",0,"red"],["c",1,"blue"],["d",0,"blue"],["private-fixture-A",1,"red"]]'
        self.assertEqual(receipt["truth_fingerprint_sha256"], sha256(canonical).hexdigest())
        self.assertNotIn("private-fixture-A", raw)
        self.assertNotIn('"sweep"', raw)
        self.assertNotIn('"boundary_score"', raw)
        self.assertEqual(requests, [])
        self.assertTrue(page.evaluate("localStorage.length === 0 && sessionStorage.length === 0"))
        self.assertTrue(page.evaluate("document.documentElement.scrollWidth <= innerWidth + 1"))
        page.locator("#clear-workbench").click()
        expect(page.locator("#truth-csv")).to_have_value("")

    def test_benchmark_lab_handoff_preserves_case_and_settings(self):
        page = self.new_context().new_page()
        page.goto(self.base + "lab.html?case=score-ties&threshold=0.65&k=7")
        handoff = page.get_by_role("link", name="Open in Workbench")
        expect(handoff).to_have_attribute("href", "workbench.html?case=score-ties&threshold=0.65&k=7")
        handoff.click()
        expect(page.locator("#threshold")).to_have_value("0.65")
        expect(page.locator("#top-k")).to_have_value("7")
        expect(page.locator("#truth-csv")).not_to_have_value("")

    def check_replay(self, colors):
        context = self.new_context(colors)
        url = self.base + "demo.html"
        page = context.new_page()
        page.goto(url)
        title = page.get_by_role("heading", name="Score report")
        expect(title).to_be_in_viewport()
        page.get_by_text("Edit reference and result IDs", exact=True).press("Enter")
        for label, value in INPUTS.items():
            page.get_by_role("textbox", name=label, exact=True).fill(value)
        page.get_by_role("button", name="Compare results").press("Enter")
        expect(title).to_be_focused()
        score_text = page.get_by_role("table").inner_text()
        with page.expect_download() as download:
            page.get_by_role("button", name="Download JSON report").press("Enter")
        saved = download.value
        self.assertEqual(saved.suggested_filename, "openomicsbench-demo-report.json")
        exported = json.loads(saved.path().read_bytes())
        self.assertAlmostEqual(exported["methods"]["first"]["f1"], 0.4)
        self.assertEqual(exported["methods"]["first"]["extra"], ["extra-a"])
        exported["methods"]["first"]["f1"] = 1
        page.close()

        fresh = context.new_page()
        fresh.goto(url, wait_until="networkidle")
        expect(fresh.locator("#report-context")).to_contain_text("Worked example")
        requests = []
        context.on("request", lambda request: requests.append(request.url))
        editor = fresh.get_by_text("Edit reference and result IDs", exact=True)
        editor.focus()
        fresh.keyboard.press("Tab")
        opener = fresh.get_by_role("button", name="Open saved JSON report")
        expect(opener).to_be_focused()
        self.assertEqual(opener.evaluate("(el) => getComputedStyle(el).outlineStyle"), "solid")
        with fresh.expect_file_chooser() as chooser:
            opener.press("Enter")
        chooser.value.set_files({
            "name": saved.suggested_filename,
            "mimeType": "application/json",
            "buffer": json.dumps(exported).encode("utf-8"),
        })
        expect(fresh.get_by_role("heading", name="Score report")).to_be_focused()
        expect(fresh.locator("#report-context")).to_contain_text("Scores recalculated")
        expect(fresh.get_by_role("table")).to_have_text(score_text, use_inner_text=True)

        editor.press("Enter")
        for label, value in INPUTS.items():
            expect(fresh.get_by_role("textbox", name=label, exact=True)).to_have_value(value)
        fresh.locator("#report-file").set_input_files({
            "name": "invalid.json", "mimeType": "application/json", "buffer": b"{",
        })
        expect(fresh.locator("#import-status")).to_contain_text("complete JSON report")
        expect(fresh.get_by_role("table")).to_have_text(score_text, use_inner_text=True)
        self.assertEqual(fresh.url, url)
        self.assertEqual(fresh.evaluate("document.documentElement.scrollWidth"), WIDTH)
        self.assertEqual(requests, [])

    def test_replay_at_mobile_width(self):
        self.check_replay("none")

    def test_replay_in_forced_colors(self):
        self.check_replay("active")

    def test_abundance_share_opens_the_same_example_and_rank(self):
        context = self.new_context()
        context.grant_permissions(["clipboard-read", "clipboard-write"], origin=self.origin)
        page = context.new_page()
        page.goto(self.base + "abundance.html")
        expect(page.get_by_role("region", name="Abundance comparison")).to_be_visible()
        page.get_by_role("combobox", name="Example", exact=True).select_option("missing")
        page.get_by_role("combobox", name="Rank", exact=True).select_option("genus")
        page.get_by_role("button", name="Copy example link").press("Enter")
        expect(page.locator("#copy-status")).to_have_text("Example link copied.")
        shared = page.evaluate("navigator.clipboard.readText()")
        self.assertEqual(parse_qs(urlsplit(shared).query), {"example": ["missing"], "rank": ["genus"]})

        fresh = context.new_page()
        fresh.goto(shared)
        expect(fresh.get_by_role("combobox", name="Example", exact=True)).to_have_value("missing")
        expect(fresh.get_by_role("combobox", name="Rank", exact=True)).to_have_value("genus")
        expect(fresh.get_by_role("link", name="Download JSON report")).to_have_attribute(
            "href", "abundance-examples/missing.json",
        )
