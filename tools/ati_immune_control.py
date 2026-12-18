#!/usr/bin/env python3
"""Can constant immune control calibrate the post-ATI rebound time?

Question: the reservoir model's ART-only ensemble rebounds in 2.4-3.7 d
(median) while ATI trials see 16-32 d. Does a single constant immune-control
term - extra cytolytic death of infected cells, or uniform neutralisation of
infection - reproduce both the published median and the rebound fraction?

Method: run the parameter ensemble (draws conditioned on productive infection),
then integrate the ATI phase with
    kill: deltaI += e        (CD8/ADCC-like killing of infected cells)
    neut: k *= (1 - f)       (antibody neutralisation of infection)
and compare with RIO placebo (median 32.2 d to 1000 copies/mL, 89% rebounded
by day 140) and A5345 (22 d, 95.6% by 168 d). No per-study tuning: one knob
value is applied to every draw.

Usage:
    python tools/ati_immune_control.py [--draws 60]

Outputs:
    outputs/ati_immune_control.csv
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
from dataclasses import replace

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src import reservoir_model as rm  # noqa: E402
from src.lib import paths, stats  # noqa: E402

DRAWS = 60
SEED = rm.EXTINCTION_SEED
THRESHOLD = 1000.0
RIO_DAY = 140.0
KNOBS = [("none", 0.0, 0.0), ("kill 0.05", 0.05, 0.0), ("kill 0.10", 0.10, 0.0),
         ("neut 0.5", 0.0, 0.5), ("neut 0.9", 0.0, 0.9)]


def immune_params(P: rm.Params, kill_extra: float = 0.0,
                  neut_frac: float = 0.0) -> rm.Params:
    """ATI parameters with extra I death and/or reduced infectivity."""
    if not 0.0 <= neut_frac < 1.0:
        raise ValueError("neut_frac must be in [0, 1)")
    base = rm.ati_params(P)
    return replace(base, deltaI=base.deltaI + kill_extra,
                   k=base.k * (1.0 - neut_frac))


def first_crossing(t, V, threshold: float = THRESHOLD) -> float:
    """Days after ATI of the first V > threshold, or nan if never."""
    idx = np.nonzero(np.asarray(V) > threshold)[0]
    return float(t[idx[0]] - rm.T_ATI) if len(idx) else float("nan")


def crossed_by(t, V, days: float, threshold: float = THRESHOLD) -> bool:
    """Whether V exceeded the threshold by ``days`` after ATI."""
    m = np.asarray(t) <= rm.T_ATI + days
    return bool(np.any(np.asarray(V)[m] > threshold))


def summarise(rows: list[dict]) -> dict:
    """Median rebound day and rebounded fraction with a Wilson interval."""
    v = np.array([r["rebound_day"] for r in rows], dtype=float)
    hits = int(np.sum([r["crossed"] for r in rows]))
    lo, hi = stats.wilson_ci(hits, len(rows))
    return {"n": len(rows), "median_days": float(np.nanmedian(v)),
            "frac_crossed": hits / len(rows), "ci_lo": lo, "ci_hi": hi}


def run_ensemble(draws: int = DRAWS, seed: int = SEED) -> list[dict]:
    """One row per (draw, knob) with the post-ATI rebound summary."""
    rng = np.random.default_rng(seed)
    rows, n = [], 0
    while n < draws:
        P, art = rm.sample_params(rng)
        r = rm.run_scenario(rm.SCENARIOS[0], base=P, art_block=art)
        if r["setpoint_V"] < rm.MIN_SETPOINT_V:
            continue
        n += 1
        y = r["_y_after_cure"]
        for name, e, f in KNOBS:
            Q = immune_params(P, e, f)
            t, Y = rm.integrate(y, Q, rm.T_ATI, rm.T_ATI + rm.ATI_DAYS, n=400)
            rows.append({"draw": n, "knob": name, "kill_extra": e,
                         "neut_frac": f, "rebound_day": first_crossing(t, Y[3]),
                         "crossed": crossed_by(t, Y[3], RIO_DAY)})
    return rows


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
    rows = run_ensemble(args.draws)
    out = []
    print(f"{'knob':10s} {'median':>7s} {'frac@140':>9s} {'95% CI':>16s}")
    for name, _, _ in KNOBS:
        s = summarise([r for r in rows if r["knob"] == name])
        out.append({"knob": name, **s})
        print(f"{name:10s} {s['median_days']:7.1f} {s['frac_crossed']:9.3f} "
              f"[{s['ci_lo']:.3f}, {s['ci_hi']:.3f}]")
    print("observed RIO placebo: median 32.2 d, 0.89 rebounded by 140 d")
    print(f"wrote {_write_csv('ati_immune_control.csv', out)}")


if __name__ == "__main__":
    main()
