#!/usr/bin/env python3
"""Fetch UNAIDS AIDSinfo downloads (estimates and related datasets).

Question: Track 4 and any epidemiological context need the current UNAIDS
release, not a hand-copied number.

Model: the AIDSinfo dataset page lists dated zip files. We parse the page,
keep the newest year per dataset, and cache the zip verbatim; the archive is
left zipped so no content is silently dropped.

Usage:
    python tools/fetch_unaids.py --list
    python tools/fetch_unaids.py [--dataset estimates|gam|kpatlasdb|ncpi|all]
        [--out-dir data/unaids] [--force]

Outputs (data/unaids/, gitignored):
    <Name>_<year>_en.zip   verbatim UNAIDS download
"""
import argparse
import os
import re
import urllib.error
import urllib.request

PAGE = "https://aidsinfo.unaids.org/dataset"
BASE = "https://aidsinfo.unaids.org"
USER_AGENT = "hiv_research-fetch/1.0"
# command-line key -> dataset name used in the download filenames
DATASETS = {"estimates": "Estimates", "gam": "GAM",
            "kpatlasdb": "KPAtlasDB", "ncpi": "NCPI"}
LINK_RE = re.compile(
    r'href="(/public/documents/([A-Za-z][A-Za-z0-9]*)_(\d{4})_en\.zip)"')
ZIP_MAGIC = b"PK\x03\x04"


def parse_dataset_links(html: str) -> dict[str, tuple[int, str]]:
    """Newest (year, path) per dataset name, independent of page order."""
    latest: dict[str, tuple[int, str]] = {}
    for path, name, year in LINK_RE.findall(html):
        year = int(year)
        if name not in latest or year > latest[name][0]:
            latest[name] = (year, path)
    return latest


def select_dataset(links: dict[str, tuple[int, str]], key: str) -> tuple[int, str]:
    """(year, absolute URL) for a command-line key, or a clear failure."""
    name = DATASETS[key]
    if name not in links:
        available = ", ".join(sorted(links)) or "none"
        raise SystemExit("dataset %s not on the page (available: %s)"
                         % (name, available))
    year, path = links[name]
    return year, BASE + path


def is_zip(payload: bytes) -> bool:
    """True when the payload starts with the ZIP local-file magic."""
    return payload.startswith(ZIP_MAGIC)


def fetch_page(url: str = PAGE, opener=urllib.request.urlopen) -> str:
    """Download the dataset page as text; fail clearly when offline."""
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with opener(request, timeout=60) as response:
            return response.read().decode("utf-8", "replace")
    except urllib.error.URLError as exc:
        raise SystemExit("cannot fetch %s (%s). Offline?"
                         % (url, getattr(exc, "reason", exc)))


def fetch(url: str, dest: str, opener=urllib.request.urlopen) -> str:
    """Stream url into dest atomically, rejecting a non-zip payload."""
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    part = dest + ".part"
    done = False
    try:
        with opener(request, timeout=120) as response:
            head = response.read(1 << 16)
            if not is_zip(head):
                raise SystemExit("unexpected payload from %s (not a zip)" % url)
            with open(part, "wb") as out:
                out.write(head)
                while True:
                    chunk = response.read(1 << 16)
                    if not chunk:
                        break
                    out.write(chunk)
        os.replace(part, dest)
        done = True
    except urllib.error.URLError as exc:
        raise SystemExit("cannot fetch %s (%s). Offline? Nothing written."
                         % (url, getattr(exc, "reason", exc)))
    finally:
        if not done and os.path.exists(part):
            os.remove(part)
    return dest


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dataset", choices=tuple(DATASETS) + ("all",),
                    default="estimates")
    ap.add_argument("--list", action="store_true",
                    help="show the available downloads and exit")
    ap.add_argument("--out-dir", default=os.path.join("data", "unaids"))
    ap.add_argument("--force", action="store_true", help="re-download cached files")
    args = ap.parse_args()

    links = parse_dataset_links(fetch_page())
    if args.list:
        for key, name in DATASETS.items():
            if name in links:
                year, path = links[name]
                print("%-10s %s  %s" % (key, year, BASE + path))
        return

    keys = list(DATASETS) if args.dataset == "all" else [args.dataset]
    for key in keys:
        _, url = select_dataset(links, key)
        dest = os.path.join(args.out_dir, os.path.basename(url))
        if os.path.exists(dest) and not args.force:
            print("cached: %s (use --force to refetch)" % dest)
            continue
        os.makedirs(args.out_dir, exist_ok=True)
        fetch(url, dest)
        print("wrote %s (%d bytes)" % (dest, os.path.getsize(dest)))


if __name__ == "__main__":
    main()
