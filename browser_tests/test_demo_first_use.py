"""Exercise the served OpenOmicsBench demos in Chromium."""

from contextlib import ExitStack
from functools import partial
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
        subprocess.run(
            [sys.executable, "-B", str(REPO / "scripts/build_abundance_demo.py"), str(pages)],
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
