#!/usr/bin/env python3
"""Inducible immune control in the ATI phase: calibrate on A5345, test the rest.

Question: a constant immune-control term cannot fit both the rebound median and
the rebound fraction (tools/ati_immune_control.py). An inducible response is
weak at low viral load and strong at high load, so it can slow the approach to
the threshold without extinguishing the infection. Does one such form, with a
single scale calibrated on A5345, reconcile RIO, pooled ATI and A5340?

Pre-registered form (fixed before running):
    extra death of infected cells = s * V / (V + K),  K = 1e4 copies/mL
K is the untreated set-point scale, where immune activation is half-maximal.
Only s is calibrated, on A5345's median rebound (22 d to 1000 copies/mL).
Success criterion: with that s, RIO's median is in [16, 32] d and its rebounded
fraction by day 140 is in the Wilson interval of 30/34, and the pooled (50
copies) and A5340 (20 copies) medians are within a factor of two of 16 and 28 d.
Anything less is recorded as a negative.

Usage:
    python tools/ati_immune_inducible.py [--draws 60]

Outputs:
    outputs/ati_immune_inducible.csv
"""
from __future__ import annotations

import argparse
import csv
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src import reservoir_model as rm  # noqa: E402
from src.lib import paths, stats  # noqa: E402

DRAWS = 60
SEED = rm.EXTINCTION_SEED
K_HALF = 1.0e4
S_GRID = (0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0)
A5345_TARGET = 22.0
RIO_DAY = 140.0
STUDIES = [("RIO placebo", 1000.0, RIO_DAY, 32.2, 0.89),
           ("Pooled ATI", 50.0, float("nan"), 16.0, float("nan")),
           ("A5340", 20.0, float("nan"), 28.0, float("nan"))]


def inducible_kill(V: float, s: float, K: float = K_HALF) -> float:
    """Saturable extra death rate of infected cells at viral load V."""
    if V <= 0.0:
        return 0.0
    return s * V / (V + K)


def rhs_induced(t, y, P: rm.Params, s: float, K: float = K_HALF):
    """The model RHS with the pre-registered inducible term added to I death."""
    T, L, I, V = y
    T, V = max(T, 0.0), max(V, 0.0)
    inf = (1.0 - P.art) * P.k * T * V
    react = (1.0 - P.lock) * (P.r + P.lra) * L
    killI = P.deltaI + P.kill_boost + P.ab_kill + inducible_kill(V, s, K)
    return [P.lam - P.dT * T - inf,
            P.alpha * inf - P.deltaL * L - react - P.edit * L,
            (1.0 - P.alpha) * inf + react - killI * I - P.edit * I,
            P.p * I - P.c * V]


def ati_with_s(y, P: rm.Params, s: float, days: float = rm.ATI_DAYS,
               n: int = 400):
    """ATI trajectory with the inducible scale s (same solver settings)."""
    t = np.linspace(0.0, days, n)
    sol = solve_ivp(rhs_induced, (0.0, days), y, args=(P, s), method="LSODA",
                    t_eval=t, max_step=5.0, rtol=1e-7, atol=1e-3)
    return sol.t, sol.y


def crossing(t, V, threshold: float) -> float:
    idx = np.nonzero(V > threshold)[0]
    return float(t[idx[0]]) if len(idx) else float("nan")


def crossed_by(t, V, threshold: float, days: float) -> bool:
    if not np.isfinite(days):
        return bool(np.any(V > threshold))
    return bool(np.any(V[t <= days] > threshold))


def calibrate(s_grid, medians, target: float) -> float:
    """Linear interpolation of the first s whose median reaches the target."""
    med = np.asarray(medians, dtype=float)
    grid = np.asarray(s_grid, dtype=float)
    ok = np.isfinite(med)
    if not ok.any():
        return float("nan")
    for a, b, ma, mb in zip(grid[:-1], grid[1:], med[:-1], med[1:]):
        if np.isfinite(ma) and np.isfinite(mb) and ma <= target <= mb:
            return float(a + (b - a) * (target - ma) / (mb - ma))
    return float(grid[ok][np.argmin(np.abs(med[ok] - target))])


def run_draws(draws: int = DRAWS, seed: int = SEED) -> list[dict]:
    """One row per (draw, s): ati state and rebound times at every threshold."""
    rng = np.random.default_rng(seed)
    rows, n = [], 0
    while n < draws:
        P, art = rm.sample_params(rng)
        r = rm.run_scenario(rm.SCENARIOS[0], base=P, art_block=art)
        if r["setpoint_V"] < rm.MIN_SETPOINT_V:
            continue
        n += 1
        y, P_ati = r["_y_after_cure"], rm.ati_params(P)
        for s in S_GRID:
            t, Y = ati_with_s(y, P_ati, s)
            row = {"draw": n, "s": s, "v_at_ati": float(y[3])}
            for thr in rm.REBOUND_THRESHOLDS:
                row[f"rebound_{int(thr)}"] = crossing(t, Y[3], thr)
            row["crossed_140"] = crossed_by(t, Y[3], 1000.0, RIO_DAY)
            rows.append(row)
    return rows


def summarise(rows: list[dict], s: float, threshold: float, day: float) -> dict:
    """ATI summary over eligible draws (suppressed at interruption, as trials)."""
    sel = [r for r in rows if r["s"] == s and r["v_at_ati"] < threshold]
    v = np.array([r[f"rebound_{int(threshold)}"] for r in sel], dtype=float)
    hits = sum(1 for r in sel if r["crossed_140"])
    lo, hi = stats.wilson_ci(hits, len(v))
    return {"s": s, "threshold": threshold, "n": len(v),
            "median_days": float(np.nanmedian(v)),
            "frac_crossed_140": hits / len(v), "ci_lo": lo, "ci_hi": hi}


def _write_csv(name: str, rows: list[dict]) -> str:
    path = os.path.join(paths.OUT, name)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (v if isinstance(v, str) else f"{v:.6g}")
                        for k, v in r.items()})
    return path


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--draws", type=int, default=DRAWS)
    args = ap.parse_args()
    paths.ensure_dir(paths.OUT)
    rows = run_draws(args.draws)

    medians = [summarise(rows, s, 1000.0, RIO_DAY)["median_days"]
               for s in S_GRID]
    print("s grid:", {s: round(m, 1) for s, m in zip(S_GRID, medians)})
    s_cal = calibrate(S_GRID, medians, A5345_TARGET)
    print(f"calibrated s = {s_cal:.3f} /day on A5345 median {A5345_TARGET} d")
    out = []
    for name, thr, day, obs_med, obs_frac in [
            ("A5345 (calibration)", 1000.0, 168.0, 22.0, 0.956), *STUDIES]:
        sm = summarise(rows, s_cal, thr, day)
        print(f"{name:20s} thr {thr:6.0f}: model median {sm['median_days']:6.1f} d "
              f"(obs {obs_med:5.1f})  model frac@140 {sm['frac_crossed_140']:.3f} "
              f"[{sm['ci_lo']:.3f}, {sm['ci_hi']:.3f}] (obs {obs_frac})")
        out.append({"study": name, "observed_median": obs_med,
                    "observed_frac": obs_frac, **sm})
    print(f"wrote {_write_csv('ati_immune_inducible.csv', out)}")


if __name__ == "__main__":
    main()
