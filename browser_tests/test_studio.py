"""Compare the interactive report with the Python scorer in offline Chromium."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from playwright.sync_api import sync_playwright

from omicsbench.studio import cases, compare, table
from omicsbench.studio_cli import studio_html


class StudioBrowserTests(unittest.TestCase):
    def test_studio(self):
        with TemporaryDirectory() as tmp, sync_playwright() as p:
            path = Path(tmp)/"studio.html"
            path.write_text(studio_html(), encoding="utf8")
            browser = p.chromium.launch()
            page = browser.new_page(offline=True)
            errors = []
            page.on("pageerror", lambda e: errors.append(str(e)))
            page.goto(path.as_uri())
            for c in cases():
                f = c["family"]
                page.evaluate("id => select(id)", c["id"])
                for cutoff in ([.25,.5,.61,.75,1] if f == "peaks" else [.5]):
                    page.evaluate("v => {el('threshold').value=v; render()}", cutoff*100)
                    web = page.evaluate("report")
                    expected = compare(f, *(table(f,c[k]) for k in ("reference","A","B")), cutoff=cutoff)
                    for k in ("A","B"):
                        for metric, value in expected[k]["metrics"].items():
                            self.assertAlmostEqual(value, web[k]["metrics"][metric], msg=c["id"]+metric)
                    self.assertAlmostEqual(web["improvement"], expected["improvement"])
            page.set_viewport_size({"width":320,"height":820})
            page.select_option("#picker","tax-swap")
            page.click("#edit")
            page.fill("#raw1","read\tlabel\nx\tA\nx\tB")
            page.click("#apply")
            self.assertIn("Duplicate",page.inner_text("#error"))
            self.assertEqual(page.evaluate("report.source"),"tax-swap")
            page.fill("#raw1",page.input_value("#raw0"))
            page.click("#apply")
            self.assertEqual(page.evaluate("report.A.metrics.accuracy"),1)
            self.assertTrue(page.evaluate("document.documentElement.scrollWidth<=innerWidth"))
            with page.expect_download() as download:
                page.click("#download")
            self.assertEqual(download.value.suggested_filename,"comparison.json")
            page.click("#reset")
            self.assertEqual(page.evaluate("report.source"),"tax-swap")
            site = Path(__file__).resolve().parents[1] / "site"
            page.goto((site / "index.html").as_uri())
            page.locator("#overlap").fill("75")
            self.assertEqual(page.inner_text("#score-a"), "0.33")
            target = page.get_attribute("#explore-peak", "href")
            self.assertEqual(target, "studio.html?overlap=75#peak-shift")
            page.goto(path.parent.as_uri() + "/" + target)
            self.assertAlmostEqual(page.evaluate("report.A.metrics.f1"), 1/3)
            self.assertGreater(page.evaluate("report.improvement"), 0)
            self.assertFalse(errors)
            browser.close()
