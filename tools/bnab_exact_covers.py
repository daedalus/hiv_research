#!/usr/bin/env python3
"""Exact minimum bnAb cocktails on the CATNAP working panel.

Coverage is a hitting-set problem - a cocktail covers the panel iff it meets
every strain's sensitive-bnAb set - so the smallest cocktails come from exact
branch and bound (`src.bnab_coverage.minimal_covers`), not from ranking by
durability. Applies the documented measurement filters of
`tools/bnab_real_cocktails.py` and reports every cover of the minimum size
(search capped at MAX_SIZE; a 4-cover enumeration can be huge, and 3 already
proves whether any pair covers the panel).

Usage:
    python tools/bnab_exact_covers.py [--matrix FILE] [--tag SUFFIX]
Outputs:
    outputs/bnab_exact_covers[_tag].csv   min size and every minimum cover
        (members joined by " | ": CATNAP bnAb names themselves contain "+",
         e.g. 10E8+VRC-PG04, so "+" cannot encode a combination)
"""
from __future__ import annotations

import argparse
import os
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tools"))

from bnab_real_cocktails import MATRIX, working_panel  # noqa: E402
from src.bnab_coverage import load_matrix, minimal_covers  # noqa: E402
from src.lib import paths  # noqa: E402

MAX_SIZE = 3


def minimum_cocktails(panel, max_size: int = MAX_SIZE):
    """(size, covers) of the smallest covering cocktails, (None, []) if none.

    ``covers`` holds every cover of that size as sorted tuples of bnAb
    indices; since none smaller exists, each is a minimal cover.
    """
    covers = minimal_covers(panel, max_size=max_size)
    if not covers:
        return None, []
    best = min(len(c) for c in covers)
    return best, sorted(tuple(sorted(c)) for c in covers if len(c) == best)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--matrix", default=MATRIX,
                    help="CATNAP panel matrix (default: the 2025 release)")
    ap.add_argument("--tag", default="", help="suffix for the output file name")
    args = ap.parse_args()

    paths.ensure_dir(paths.OUT)
    panel = working_panel(load_matrix(args.matrix))
    size, covers = minimum_cocktails(panel)
    rows = [{"k": size, "combo": " | ".join(panel.bnabs[i] for i in c)}
            for c in covers]
    out = os.path.join(paths.OUT, f"bnab_exact_covers{args.tag}.csv")
    pd.DataFrame(rows).to_csv(out, index=False)

    print(f"panel {len(panel.bnabs)} bnAbs x {len(panel.strains)} strains")
    if size is None:
        print(f"no cover of size <= {MAX_SIZE}")
    else:
        print(f"minimum cover size {size}: {len(covers)} covers, "
              f"e.g. {rows[0]['combo']}")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
