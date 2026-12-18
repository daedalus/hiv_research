#!/usr/bin/env python3
"""Escape-profile conservation across strains and antibodies (independent DMS).

Question: do DMS escape profiles for bnAbs of the same or different epitope
classes overlap across two divergent Env strains, and does any overlap
survive tolerance matching and multiplicity control?

Model: per (strain, antibody), positions are HXB2 integers (insertion codes
dropped) and the escape score is the maximum escape_mean over mutations at a
position. A pair's overlap is the Jaccard index of the top-k positions against
a size-matched random-position null over the positions both datasets observe;
the null is the exact hypergeometric tail for the number of shared positions
(+1 not needed: it is exact). The tolerance control restricts to positions
above the median entry effect in both strains, so shared mutational tolerance
cannot create the overlap. Four pairs are pre-registered (same antibody across
strains; different antibodies within a strain) and the 8 p-values (raw and
tolerance-matched) are BH-corrected.

Usage:
    python tools/dms_escape_conservation.py [--data-dir DIR] [--k 20]

Outputs:
    outputs/dms_escape_conservation.csv
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src.lib import paths, stats  # noqa: E402

DATA = os.path.join(paths.DATA, "dms", "3bnc117_101074")
# (strain A, antibody A, strain B, antibody B, label); fixed before the run.
PAIRS = [
    ("BF520", "10-1074", "TRO11", "10-1074", "same_ab_10-1074"),
    ("BF520", "3BNC117", "TRO11", "3BNC117", "same_ab_3BNC117"),
    ("BF520", "10-1074", "BF520", "3BNC117", "diff_ab_BF520"),
    ("TRO11", "10-1074", "TRO11", "3BNC117", "diff_ab_TRO11"),
]
K = 20


def hxb2_position(tokens: pd.Series) -> pd.Series:
    """Integer HXB2 position from tokens like '184' or '2a' (nan if none)."""
    return pd.to_numeric(tokens.astype(str).str.extract(r"^(\d+)")[0],
                        errors="coerce")


def load_scores(path: str, value_col: str, how: str = "max") -> pd.Series:
    """Per HXB2 position score, aggregated over the mutation rows."""
    df = pd.read_csv(path)
    df = df.assign(hxb2=hxb2_position(df["site"])).dropna(subset=["hxb2"])
    if df.empty:
        return pd.Series(dtype=float)
    grouped = df.groupby("hxb2")[value_col]
    return grouped.max() if how == "max" else grouped.median()


def top_set(values: pd.Series, k: int) -> set:
    """The k highest-scoring positions (ties broken by position for stability)."""
    k = min(k, len(values))
    order = sorted(values.index, key=lambda pos: (-values[pos], pos))
    return set(order[:k])


def jaccard(a: set, b: set) -> float:
    return len(a & b) / len(a | b) if (a or b) else 0.0


def shared_pvalue(n_positions: int, k: int, shared: int) -> float:
    """Exact P(|A and B| >= shared) for two random k-subsets of n positions."""
    if n_positions <= 0 or k <= 0:
        return 1.0
    k = min(k, n_positions)
    return float(hypergeom.sf(shared - 1, n_positions, k, k))


def tolerance_matched(common: list, tol_a: pd.Series,
                      tol_b: pd.Series) -> list:
    """Positions above the median entry effect in both strains."""
    ta = tol_a.reindex(common)
    tb = tol_b.reindex(common)
    keep = (ta > ta.median()) & (tb > tb.median())
    return [p for p, k in zip(common, keep.fillna(False)) if k]


def analyse(data_dir: str = DATA, k: int = K) -> list[dict]:
    """All pre-registered comparisons, raw and tolerance-matched, with BH q."""
    cond = {(strain, ab): load_scores(
                os.path.join(data_dir, f"{strain}_Env_{ab}_mut_effects_filtered.csv"),
                "escape_mean")
            for strain in ("BF520", "TRO11") for ab in ("10-1074", "3BNC117")}
    tol = {strain: load_scores(os.path.join(data_dir, f"{strain}_func.csv"),
                               "effect", how="median")
           for strain in ("BF520", "TRO11")}
    rows = []
    for st_a, ab_a, st_b, ab_b, label in PAIRS:
        va, vb = cond[(st_a, ab_a)], cond[(st_b, ab_b)]
        common = sorted(set(va.index) & set(vb.index))
        for mode in ("all", "tolerance"):
            positions = (common if mode == "all"
                         else tolerance_matched(common, tol[st_a], tol[st_b]))
            kk = min(k, len(positions))
            set_a = top_set(va.reindex(positions), kk)
            set_b = top_set(vb.reindex(positions), kk)
            shared = len(set_a & set_b)
            rows.append({
                "pair": label, "mode": mode, "n_positions": len(positions),
                "k": kk, "shared": shared,
                "jaccard": jaccard(set_a, set_b),
                "p": shared_pvalue(len(positions), kk, shared),
            })
    q = stats.bh_qvalues(np.array([r["p"] for r in rows]))
    for row, qval in zip(rows, q):
        row["q"] = float(qval)
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data-dir", default=DATA)
    ap.add_argument("--k", type=int, default=K)
    args = ap.parse_args()

    rows = analyse(args.data_dir, args.k)
    print(f"{'pair':18s} {'mode':10s} {'n':>5s} {'shared':>6s} "
          f"{'J':>6s} {'p':>8s} {'q':>8s}")
    for r in rows:
        print(f"{r['pair']:18s} {r['mode']:10s} {r['n_positions']:5d} "
              f"{r['shared']:6d} {r['jaccard']:6.3f} {r['p']:8.5f} {r['q']:8.5f}")

    paths.ensure_dir(paths.OUT)
    out = os.path.join(paths.OUT, "dms_escape_conservation.csv")
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
