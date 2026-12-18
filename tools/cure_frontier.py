#!/usr/bin/env python3
"""Cure-probability frontier in intervention space (exact, illustrative model).

Question: which per-cell L-loss mechanisms cross the 50% body-scale cure
threshold, and is the frontier one-dimensional in lambda_L?

Model: the exact extinction probability from Track 2,
P(cure by t) = q_L(t)^L q_I(t)^I q_V(t)^V, at body scale. Two claims are
pre-specified and then tested, not assumed:
  A (strict): the 730-day cure probability depends on the intervention only
    through lambda_L = deltaL + edit + (1-lock)(r+lra).
  B (near the frontier): within 0.002/day of the 50% threshold the residual
    dependence is negligible (< 0.01 dex), so the frontier location is
    one-dimensional even if A fails far below it.
A fails far below the frontier, where the body-scale N amplifies a small
I/V-transient difference; B is what makes the frontier trustworthy.

Usage:
    python tools/cure_frontier.py [--near 0.002] [--tol 0.01]

Outputs:
    outputs/cure_frontier.csv   one row per grid point
"""
from __future__ import annotations

import argparse
import csv
import itertools
import os
import sys
from dataclasses import replace

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src import reservoir_model as rm  # noqa: E402
from src.lib import paths  # noqa: E402

# One point per intervention combination; the frontier should not depend on
# how the same lambda is split between edit and reactivation.
GRID = {
    "edit": (0.0, 0.005, 0.01, 0.0148, 0.02, 0.05),
    "lra": (0.0, 0.005, 0.0148),
    "lock": (0.0, 0.98),
    "kill_boost": (0.0, 0.5),
}
NEAR = 0.002
TOL_DEX = 0.01
HALF_LOG10 = -0.30103


def grid_points(grid: dict = GRID) -> list[dict]:
    """Every combination of the grid, as parameter dictionaries."""
    keys = list(grid)
    return [dict(zip(keys, values))
            for values in itertools.product(*(grid[k] for k in keys))]


def frontier_rows(points: list[dict], y0, days: float = rm.CURE_DAYS,
                  volume: float = rm.VOLUME_ML) -> list[dict]:
    """Exact body-scale log10 cure probability for each intervention point."""
    rows = []
    for cfg in points:
        P = replace(rm.Params(art=rm.ART_BLOCK), **cfg)
        ex = rm.exact_extinction(P, y0, days, volume)
        rows.append({"lambda": rm.reservoir_loss_rate(P),
                     "log10_p": ex["log10_p"], **cfg})
    return rows


def group_spread(rows: list[dict], digits: int = 9) -> dict[float, float]:
    """Max minus min log10 P within each (rounded) lambda group."""
    groups: dict[float, list[float]] = {}
    for r in rows:
        groups.setdefault(round(r["lambda"], digits), []).append(r["log10_p"])
    return {k: max(v) - min(v) for k, v in groups.items()}


def summarise(rows: list[dict], threshold: float, near: float = NEAR,
              tol: float = TOL_DEX) -> dict:
    """Global and near-frontier residuals, and which claim survives."""
    spreads = group_spread(rows)
    near_rows = [r for r in rows if abs(r["lambda"] - threshold) <= near]
    near_spreads = group_spread(near_rows)
    global_max = max(spreads.values()) if spreads else float("nan")
    near_max = max(near_spreads.values()) if near_spreads else float("nan")
    closest = min(rows, key=lambda r: abs(r["log10_p"] - HALF_LOG10))
    return {"threshold_lambda": threshold,
            "claim_A_global_max_spread": global_max,
            "claim_A_holds": global_max <= tol,
            "claim_B_near_max_spread": near_max,
            "claim_B_holds": near_max <= tol,
            "closest_log10_p": closest["log10_p"],
            "closest_lambda": closest["lambda"],
            "n_points": len(rows)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--near", type=float, default=NEAR)
    ap.add_argument("--tol", type=float, default=TOL_DEX)
    args = ap.parse_args()

    art = rm.run_scenario(rm.SCENARIOS[0])
    y0 = art["_y_after_cure"]
    n_body = y0[1] * rm.VOLUME_ML
    threshold = rm.cure_threshold_rate(n_body, rm.CURE_DAYS)
    rows = frontier_rows(grid_points(), y0)
    s = summarise(rows, threshold, args.near, args.tol)

    print(f"N_body {n_body:.0f}; 50% threshold lambda* {threshold:.6f}/day")
    print(f"claim A (strict one-dimensional): max spread "
          f"{s['claim_A_global_max_spread']:.3f} dex -> "
          f"{'holds' if s['claim_A_holds'] else 'DISPROVED'}")
    print(f"claim B (near frontier): max spread "
          f"{s['claim_B_near_max_spread']:.4f} dex -> "
          f"{'holds' if s['claim_B_holds'] else 'DISPROVED'}")
    print(f"closest grid point to 50%: log10P {s['closest_log10_p']:.5f} "
          f"at lambda {s['closest_lambda']:.6f}")

    paths.ensure_dir(paths.OUT)
    out = os.path.join(paths.OUT, "cure_frontier.csv")
    with open(out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
