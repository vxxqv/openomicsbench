import json
import re
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


class SiteCatalogTests(unittest.TestCase):
    def test_static_count_matches_generated_catalog(self):
        # The browser updates this count from the same four groups once JavaScript loads.
        inventory = json.loads((ROOT / "catalog/collection.json").read_text(encoding="utf-8"))
        expected = sum(len(inventory[group]) for group in ("objects", "sequences", "single_cell", "intervals"))
        page = (ROOT / "site/index.html").read_text(encoding="utf-8")
        fallback = re.search(r'id="benchmark-count"[^>]*>\s*(\d+)\s*<', page)
        self.assertIsNotNone(fallback, "The catalog needs a count before JavaScript loads")
        self.assertEqual(int(fallback.group(1)), expected)
