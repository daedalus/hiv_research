#!/usr/bin/env python3
"""Exact extinction probabilities for the reservoir model (no Monte Carlo).

Question: the SSA extinction layer reports P(extinct) with a zero CI at body
scale, so "0.00" is an upper bound, not a measurement. For the linearised
process the extinction probability is exact and closed form.

Model: with target cells held fixed, the generating function of (L, I, V)
stays a product, so P(extinct by t | L, I, V) = q_L(t)^L q_I(t)^I q_V(t)^V,
where q solves a 3-D backward ODE from q(0) = 0. Once the fast I/V chain has
died out, q_L(t) = 1 - exp(-lambda t) with
lambda = deltaL + edit + (1-lock)(r + lra), so body-scale cure is governed by
N*exp(-lambda t): the 50% threshold is lambda*t = ln(N/ln 2).

Checks:
  - SSA validation on small states (exact vs Gillespie, Wilson CI);
  - scenario table at 1 mL and body scale;
  - the scenario's own 50% cure threshold.

Usage:
    python tools/reservoir_exact.py [--reps 2000] [--seed 0]

Outputs:
    outputs/reservoir_exact.csv
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src import reservoir_model as rm  # noqa: E402
from src.lib import paths, stats  # noqa: E402

REPS = 2000
SEED = 0
# Small states where the exact probability is in a range the SSA can resolve;
# each is (label, Params, initial (L, I, V), days).
VALIDATION = [
    ("edit 0.02, 5L", rm.Params(art=rm.ART_BLOCK, edit=0.02), (5, 1, 2), 30.0),
    ("edit 0.02, 2L", rm.Params(art=rm.ART_BLOCK, edit=0.02), (2, 1, 2), 30.0),
    ("edit 0.05, 5L", rm.Params(art=rm.ART_BLOCK, edit=0.05), (5, 2, 5), 30.0),
]


def ssa_extinct(P: rm.Params, T: float, init, days: float,
                reps: int = REPS, seed: int = SEED) -> dict:
    """Gillespie estimate of P(L=I=V=0 by ``days``) with a Wilson interval."""
    rng = np.random.default_rng(seed)
    latent, infected, virus = init
    hits = 0
    for _ in range(reps):
        _, left_l, left_i, left_v = rm._simulate_one(
            rng, P, T, latent, infected, virus, days)
        hits += (left_l == 0 and left_i == 0 and left_v == 0)
    lo, hi = stats.wilson_ci(hits, reps)
    return {"p": hits / reps, "lo": lo, "hi": hi, "n": reps}


def validation_rows(reps: int = REPS, seed: int = SEED) -> list[dict]:
    T = rm.Params().lam / rm.Params().dT
    rows = []
    for label, P, init, days in VALIDATION:
        ssa = ssa_extinct(P, T, init, days, reps, seed)
        exact = rm.exact_extinction(P, (T, *init), days)
        rows.append({"check": label, "days": days, "init": "x".join(map(str, init)),
                     "ssa_p": ssa["p"], "ssa_lo": ssa["lo"], "ssa_hi": ssa["hi"],
                     "ssa_n": ssa["n"], "exact_p": exact["p"],
                     "exact_log10_p": exact["log10_p"],
                     "ssa_contains_exact": ssa["lo"] <= exact["p"] <= ssa["hi"]})
    return rows


def scenario_rows() -> list[dict]:
    rows = []
    for sc in rm.SCENARIOS:
        r = rm.run_scenario(sc)
        P, y = r["_P_cure"], r["_y_after_cure"]
        ex_ml = rm.exact_extinction(P, y, rm.CURE_DAYS, volume=1.0)
        ex_body = rm.exact_extinction(P, y, rm.CURE_DAYS, volume=rm.VOLUME_ML)
        lam = rm.reservoir_loss_rate(P)
        n_body = y[1] * rm.VOLUME_ML
        threshold = rm.cure_threshold_rate(n_body, rm.CURE_DAYS)
        rows.append({
            "scenario": sc.name,
            "reservoir_after_cure_per_mL": r["reservoir_after_cure"],
            "n_latent_body": n_body,
            "lambda": lam,
            "q_L": ex_body["q_L"], "q_I": ex_body["q_I"], "q_V": ex_body["q_V"],
            "log10_p_ml": ex_ml["log10_p"], "p_ml": ex_ml["p"],
            "log10_p_body": ex_body["log10_p"], "p_body": ex_body["p"],
            "half_cure_rate": threshold,
            "lambda_over_half_cure": lam / threshold if threshold else float("nan"),
            "expected_cure_days": rm.expected_cure_days(P, y, rm.VOLUME_ML),
        })
    return rows


def _write_csv(name: str, rows: list[dict]) -> str:
    import csv

    path = os.path.join(paths.OUT, name)
    keys: list[str] = []
    for r in rows:
        keys.extend(k for k in r if k not in keys)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=keys, lineterminator="\n")
        writer.writeheader()
        for r in rows:
            writer.writerow({k: (v if isinstance(v, str) else f"{v:.6g}")
                             for k, v in r.items()})
    return path


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--reps", type=int, default=REPS)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    paths.ensure_dir(paths.OUT)

    print("SSA validation (exact vs Gillespie):")
    val = validation_rows(args.reps, args.seed)
    for r in val:
        print(f"  {r['check']:14s} init={r['init']:6s} "
              f"SSA {r['ssa_p']:.4f} [{r['ssa_lo']:.4f}, {r['ssa_hi']:.4f}] "
              f"exact {r['exact_p']:.4f} ({r['exact_log10_p']:.3f} dex) "
              f"{'ok' if r['ssa_contains_exact'] else 'MISS'}")

    print("\nScenario table (exact, 730-day horizon):")
    scen = scenario_rows()
    print(f"  {'scenario':18s} {'N_body':>10s} {'lambda':>8s} {'log10P_mL':>10s} "
          f"{'log10P_body':>12s} {'lambda/thr':>10s} {'E[days]':>10s}")
    for r in scen:
        print(f"  {r['scenario']:18s} {r['n_latent_body']:10.4g} {r['lambda']:8.5f} "
              f"{r['log10_p_ml']:10.3f} {r['log10_p_body']:12.1f} "
              f"{r['lambda_over_half_cure']:10.2f} {r['expected_cure_days']:10.1f}")

    path = _write_csv("reservoir_exact.csv", val + scen)
    print(f"\nwrote {path}")


if __name__ == "__main__":
    main()
