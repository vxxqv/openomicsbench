from datetime import datetime, timezone
import unittest
from unittest.mock import patch
from urllib.error import HTTPError

from scripts.build_release_scorecard import FORMAT, REPO, all_pages, capture, previous_snapshot, with_history


class ReleaseScorecardTests(unittest.TestCase):
    def test_pagination_continues_past_full_page(self):
        def get(path):
            return list(range(100)) if path.endswith("page=1") else [100]

        self.assertEqual(list(all_pages(get, "/releases")), list(range(101)))

    def test_snapshot_counts_uploaded_assets_and_keeps_releases_without_assets(self):
        def get(path):
            if path == "/repos/" + REPO:
                return {"full_name": REPO, "stargazers_count": 12}
            if "/assets?" in path:
                return [
                    {"name": "wheel", "state": "uploaded", "download_count": 0},
                    {"name": "source", "state": "uploaded", "download_count": 2},
                    {"name": "pending", "state": "starter"},
                ] if "/2/" in path else []
            return [
                {"tag_name": "v3", "id": 3, "draft": True, "published_at": None},
                {"tag_name": "v2", "id": 2, "draft": False, "published_at": "2026-02-02T00:00:00Z", "prerelease": True},
                {"tag_name": "v1", "id": 1, "draft": False, "published_at": "2026-02-01T00:00:00Z", "prerelease": False},
            ]

        snapshot = capture(get, datetime(2026, 2, 4, tzinfo=timezone.utc))
        self.assertEqual(snapshot["stars"], 12)
        newest, oldest = snapshot["releases"]
        self.assertEqual(newest["tag"], "v2")
        self.assertEqual(newest["downloads"], 2)
        self.assertEqual(newest["assets"][1], {"name": "wheel", "downloads": 0})
        self.assertTrue(newest["prerelease"])
        self.assertEqual(oldest["tag"], "v1")
        self.assertIsNone(oldest["downloads"])

    def test_same_utc_day_replaces_sample_and_other_days_are_preserved(self):
        def current(captured, stars, downloads):
            return {"captured_at": captured, "stars": stars, "releases": [{"tag": "v1", "downloads": downloads}]}

        first = with_history(current("2026-02-04T01:00:00+00:00", 6, None), None)
        second = with_history(current("2026-02-05T01:00:00+00:00", 7, 0), first)
        refreshed = with_history(current("2026-02-05T02:00:00+00:00", 8, 1), second)
        self.assertEqual(refreshed["format"], FORMAT)
        self.assertEqual(refreshed["history"], [
            {"date": "2026-02-04", "stars": 6, "downloads": {"v1": None}},
            {"date": "2026-02-05", "stars": 8, "downloads": {"v1": 1}},
        ])
        with self.assertRaisesRegex(ValueError, "newer capture"):
            with_history(second["latest"], refreshed)

    def test_existing_metrics_errors_do_not_initialize_empty_history(self):
        url = "https://example.test/history.json"
        with patch("scripts.build_release_scorecard.read_json", side_effect=HTTPError(url, 404, "", None, None)):
            self.assertIsNone(previous_snapshot(url))
        with patch("scripts.build_release_scorecard.read_json", side_effect=HTTPError(url, 503, "", None, None)):
            with self.assertRaises(HTTPError):
                previous_snapshot(url)
        with self.assertRaisesRegex(ValueError, "unexpected format"):
            with_history({"captured_at": "2026-02-05T02:00:00+00:00"}, {"format": "different"})
