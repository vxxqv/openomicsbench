"""Collect public GitHub usage counts and preserve the deployed daily history."""

from __future__ import annotations

import argparse
from datetime import date, datetime, timezone
import json
import os
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import Request, urlopen


REPO = "vxxqv/openomicsbench"
FORMAT = "openomicsbench-release-scorecard-v1"
API_BASE = "https://api.github.com"


def read_json(url: str, headers: dict[str, str]) -> object:
    with urlopen(Request(url, headers=headers), timeout=30) as response:
        return json.load(response)


def all_pages(get, resource: str):
    for page in range(1, 101):
        rows = get(resource + "?" + urlencode({"per_page": 100, "page": page}))
        if not isinstance(rows, list):
            raise ValueError(f"{resource} returned an invalid page")
        yield from rows
        if len(rows) < 100:
            return
    raise ValueError(f"Too many pages at {resource}")


def count(value: object) -> int:
    if type(value) is not int or value < 0:
        raise ValueError("GitHub returned a missing or invalid count")
    return value


def capture(get, now: datetime) -> dict:
    base = "/repos/" + REPO
    repo = get(base)
    if repo["full_name"].lower() != REPO:
        raise ValueError("The GitHub API returned a different repository")
    releases = []
    seen = set()
    for release in all_pages(get, base + "/releases"):
        if release["draft"] or not release["published_at"]:
            continue
        tag = release["tag_name"]
        if tag in seen:
            raise ValueError(f"Release {tag} appeared twice during pagination")
        seen.add(tag)
        assets = [
            {"name": asset["name"], "downloads": count(asset["download_count"])}
            for asset in all_pages(get, base + f"/releases/{release['id']}/assets")
            if asset["state"] == "uploaded"
        ]
        releases.append({
            "tag": tag,
            "published_at": release["published_at"],
            "prerelease": release["prerelease"],
            "assets": sorted(assets, key=lambda item: item["name"]),
            "downloads": sum(asset["downloads"] for asset in assets) if assets else None,
        })
    releases.sort(key=lambda item: (item["published_at"], item["tag"]), reverse=True)
    return {
        "captured_at": now.astimezone(timezone.utc).isoformat(),
        "stars": count(repo["stargazers_count"]),
        "releases": releases,
    }


def with_history(current: dict, previous: dict | None) -> dict:
    history = {}
    captured_at = datetime.fromisoformat(current["captured_at"])
    today = captured_at.date()
    if previous is not None:
        if previous["format"] != FORMAT or previous["repository"] != REPO:
            raise ValueError("The deployed history has an unexpected format or source")
        for record in previous["history"]:
            day = date.fromisoformat(record["date"])
            if day > today or day in history:
                raise ValueError("The deployed history has an invalid date")
            count(record["stars"])
            for downloads in record["downloads"].values():
                if downloads is not None:
                    count(downloads)
            history[day] = record
        if not history or datetime.fromisoformat(previous["latest"]["captured_at"]) > captured_at:
            raise ValueError("The deployed scorecard has empty history or a newer capture")
    history[today] = {
        "date": today.isoformat(),
        "stars": current["stars"],
        "downloads": {release["tag"]: release["downloads"] for release in current["releases"]},
    }
    return {
        "format": FORMAT,
        "repository": REPO,
        "latest": current,
        "history": [history[day] for day in sorted(history)],
    }


def previous_snapshot(url: str | None) -> dict | None:
    if url is None:
        return None
    try:
        cache_bust = urlencode({"capture": datetime.now(timezone.utc).isoformat()})
        return read_json(url + "?" + cache_bust, {"User-Agent": "OpenOmicsBench-Scorecard", "Cache-Control": "no-cache"})
    except HTTPError as exc:
        if exc.code != 404:
            raise
        return None


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--previous-url", help="URL of the most recently deployed scorecard JSON")
    args = parser.parse_args()
    headers = {
        "Accept": "application/vnd.github+json",
        "X-GitHub-Api-Version": "2022-11-28",
        "User-Agent": "OpenOmicsBench-Scorecard",
    }
    explicit_token = os.environ.get("GITHUB_TOKEN")
    if explicit_token:
        headers["Authorization"] = "Bearer " + explicit_token
    previous = previous_snapshot(args.previous_url)
    current = capture(lambda path: read_json(API_BASE + path, headers), datetime.now(timezone.utc))
    scorecard = with_history(current, previous)
    args.output.write_text(json.dumps(scorecard, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"Captured {len(current['releases'])} public releases and {len(scorecard['history'])} daily samples.")


if __name__ == "__main__":
    main()
