#!/usr/bin/env python3
"""Fetch the HIVoligoDB SQLite database from GitHub.

HIVoligoDB (Carneiro et al., Database 2017) is a curated catalogue of HIV-1
and HIV-2 primers and probes with MSA conservation scores. The repository
ships one SQLite file; the download is pinned to a commit so the bytes are
reproducible. Results are cached: rerun with --force to refresh.

Usage:
  fetch_hivoligodb.py [--out-dir data/hivoligodb] [--force]

Outputs:
  data/hivoligodb/HIVoligoID.sqlite   the database (read-only use)
"""
import argparse
import os
import urllib.error
import urllib.request

OWNER = "joaomiguelsov"
REPO = "HIVoligoDB-database"
# main at first fetch; move it only with a deliberate refetch.
PINNED_COMMIT = "068df36689299231163a2a2e40ef01c906935be9"
DB_NAME = "HIVoligoID.sqlite"


def raw_url(commit=PINNED_COMMIT, name=DB_NAME):
    """Raw-file URL for one repository file at a pinned commit."""
    return "https://raw.githubusercontent.com/%s/%s/%s/%s" % (
        OWNER, REPO, commit, name)


def fetch(url, dest, opener=urllib.request.urlopen):
    """Download url to dest atomically; a failure leaves nothing behind."""
    part = dest + ".part"
    try:
        with opener(url, timeout=120) as fh, open(part, "wb") as out:
            while True:
                chunk = fh.read(1 << 16)
                if not chunk:
                    break
                out.write(chunk)
    except urllib.error.URLError as exc:
        if os.path.exists(part):
            os.remove(part)
        raise SystemExit("cannot fetch %s (%s). Offline? Nothing written."
                         % (url, getattr(exc, "reason", exc)))
    os.replace(part, dest)
    return dest


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out-dir", default=os.path.join("data", "hivoligodb"))
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    dest = os.path.join(args.out_dir, DB_NAME)
    if os.path.exists(dest) and not args.force:
        print("cached: %s (use --force to refetch)" % dest)
        return
    os.makedirs(args.out_dir, exist_ok=True)
    fetch(raw_url(), dest)
    print("wrote %s (%d bytes)" % (dest, os.path.getsize(dest)))


if __name__ == "__main__":
    main()
