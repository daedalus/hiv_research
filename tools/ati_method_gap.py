#!/usr/bin/env python3
"""Attribute the ATI rebound-time gap: draw selection vs stochastic ingredients.

Question: the deterministic per-mL ATI and the whole-body stochastic ATI appear
to disagree by ~30x (3.7 d ensemble median vs 118 d for ART). Which ingredient
drives it - the lognormal reservoir, cell-level extinction, or the deterministic
finish - or is it the initial condition?

Method: on the same ensemble draws, compare the deterministic per-mL rebound
time with the whole-body stochastic median, and the stochastic median with
reservoir_sigma = 0 (lognormal removed). Also run the documented baseline draw.
The paired stochastic/deterministic ratio isolates the stochastic ingredients;
the baseline-vs-ensemble difference isolates draw selection.

Usage:
    python tools/ati_method_gap.py [--draws 20] [--reps 20]

Outputs:
    outputs/ati_method_gap.csv
"""
from __future__ import annotations

import argparse
import csv
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src import reservoir_model as rm  # noqa: E402
from src.lib import paths  # noqa: E402

DRAWS = 20
REPS = 20
SEED = rm.EXTINCTION_SEED
THRESHOLD = 1000.0


def paired_ratio(a, b) -> float:
    """Median of a/b over finite pairs (the paired stochastic/deterministic scale)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    ok = np.isfinite(a) & np.isfinite(b) & (b > 0)
    return float(np.median(a[ok] / b[ok])) if ok.any() else float("nan")


def summarise(det, stoch, stoch_no_sigma, v_at_ati) -> dict:
    """Medians and the paired ratio for one ensemble."""
    return {"n": len(det),
            "v_at_ati_median": float(np.median(v_at_ati)),
            "det_median": float(np.nanmedian(det)),
            "stoch_median": float(np.nanmedian(stoch)),
            "stoch_no_sigma_median": float(np.nanmedian(stoch_no_sigma)),
            "paired_ratio": paired_ratio(stoch, det)}


def run_ensemble(draws: int = DRAWS, reps: int = REPS) -> tuple[list, list, list, list]:
    """(deterministic, stochastic, stochastic sigma=0, v_at_ati) on shared draws."""
    rng = np.random.default_rng(SEED)
    det, st, st0, vs = [], [], [], []
    n = 0
    while n < draws:
        P, art = rm.sample_params(rng)
        r = rm.run_scenario(rm.SCENARIOS[0], base=P, art_block=art)
        if r["setpoint_V"] < rm.MIN_SETPOINT_V:
            continue
        n += 1
        y = r["_y_after_cure"]
        det.append(r["rebound_days"][THRESHOLD])
        vs.append(y[3])
        st.append(rm.stochastic_ati(P, y, n_rep=reps, seed=0,
                                    threshold=THRESHOLD)["median_rebound_day"])
        st0.append(rm.stochastic_ati(P, y, n_rep=reps, seed=0, threshold=THRESHOLD,
                                     reservoir_sigma=0.0)["median_rebound_day"])
    return det, st, st0, vs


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
    ap.add_argument("--reps", type=int, default=REPS)
    args = ap.parse_args()
    paths.ensure_dir(paths.OUT)
    det, st, st0, vs = run_ensemble(args.draws, args.reps)
    s = summarise(det, st, st0, vs)
    r = rm.run_scenario(rm.SCENARIOS[0])
    y = r["_y_after_cure"]
    base_st = rm.stochastic_ati(rm.Params(), y, n_rep=args.reps, seed=0,
                                threshold=THRESHOLD)["median_rebound_day"]
    print(f"draws {s['n']}, median v_at_ati {s['v_at_ati_median']:.3g}")
    print(f"deterministic per-mL median   {s['det_median']:7.1f} d")
    print(f"stochastic whole-body median {s['stoch_median']:7.1f} d")
    print(f"stochastic, no lognormal     {s['stoch_no_sigma_median']:7.1f} d")
    print(f"paired stochastic/deterministic ratio {s['paired_ratio']:.2f}")
    print(f"baseline draw: deterministic {r['rebound_days'][THRESHOLD]:.1f} d, "
          f"stochastic {base_st:.1f} d, V0 {y[3]:.3g}")
    rows = [{"quantity": k, "value": v} for k, v in s.items()]
    rows += [{"quantity": "baseline_det", "value": r["rebound_days"][THRESHOLD]},
             {"quantity": "baseline_stoch", "value": base_st},
             {"quantity": "baseline_v_at_ati", "value": y[3]}]
    print(f"wrote {_write_csv('ati_method_gap.csv', rows)}")


if __name__ == "__main__":
    main()
