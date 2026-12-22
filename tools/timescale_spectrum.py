#!/usr/bin/env python3
"""Timescale spectrum and slow-manifold check of the Track 2 reservoir ODE.

Question: is the four-compartment model singularly perturbed in each phase,
and does the reduced latent rate predict the cure-phase reduction?

Model: the Jacobian of reservoir_model.rhs in closed form. Per phase (cure and
ATI, per scenario) we report:
  - the four eigenvalues (real parts) and eps = min|Re| / max|Re|;
  - the effective I-chain reproduction R = (1-alpha)(1-art) k T p / (c killI)
    and the slow growth rate g = Re lambda_max of the I/V block;
  - lambda_L = deltaL + edit + (1-lock)(r+lra) and the outer solution
    predicted_dex = lambda_L * days / ln 10, next to the ODE's measured
    log10 reduction.
At ATI R ~ 1.04, so g = killI (R-1) / (1 + killI/c) is a difference of O(1)
terms: rebound time t ~ (1/g) ln(V_thr/V0) has |dt/d ln g| = t/g, which is
why rebound days are not identified. Under ART + cure the I/V modes are
O(1/day) against lambda_L = O(1e-3/day), so the reduction is lambda_L-limited
to ~0.1 dex.

Usage:
    python tools/timescale_spectrum.py [--days 730]

Outputs:
    outputs/reservoir_timescales.csv
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src import reservoir_model as rm  # noqa: E402
from src.lib import paths  # noqa: E402

FIELDS = ["phase", "scenario", "T", "L", "I", "V",
          "eig1", "eig2", "eig3", "eig4", "eps",
          "R", "growth", "lambda_L", "predicted_dex", "measured_dex"]


def kill_i(P: rm.Params) -> float:
    """Per-capita loss rate of productively infected cells, all mechanisms."""
    return P.deltaI + P.kill_boost + P.ab_kill + P.edit


def jacobian(P: rm.Params, y) -> np.ndarray:
    """Closed-form Jacobian of ``rm.rhs`` at state ``y = [T, L, I, V]``."""
    T, _, _, V = y
    kk = (1.0 - P.art) * P.k              # ART-blocked infection rate
    react = (1.0 - P.lock) * (P.r + P.lra)
    ki = kill_i(P)
    return np.array([
        [-P.dT - kk * V, 0.0, 0.0, -kk * T],
        [P.alpha * kk * V, -(P.deltaL + P.edit + react), 0.0, P.alpha * kk * T],
        [(1.0 - P.alpha) * kk * V, react, -ki, (1.0 - P.alpha) * kk * T],
        [0.0, 0.0, P.p, -P.c],
    ])


def iv_block(P: rm.Params, T: float) -> np.ndarray:
    """The (I, V) block with T frozen: [[-killI, (1-alpha) k' T], [p, -c]]."""
    kk = (1.0 - P.art) * P.k
    return np.array([[-kill_i(P), (1.0 - P.alpha) * kk * T],
                     [P.p, -P.c]])


def iv_eigenvalues(P: rm.Params, T: float) -> np.ndarray:
    """Real parts of the (I, V) block eigenvalues, ascending."""
    return np.sort(np.linalg.eigvals(iv_block(P, T)).real)


def effective_reproduction(P: rm.Params, T: float) -> float:
    """Mean I -> I offspring: R = (1-alpha)(1-art) k T p / (c killI)."""
    return ((1.0 - P.alpha) * (1.0 - P.art) * P.k * T * P.p
            / (P.c * kill_i(P)))


def growth_rate(P: rm.Params, T: float) -> float:
    """Slowest-mode growth rate of the I/V block (positive at ATI)."""
    return float(iv_eigenvalues(P, T)[-1])


def predicted_dex(P: rm.Params, days: float) -> float:
    """Outer solution: log10 latent reduction = lambda_L * days / ln 10."""
    return rm.reservoir_loss_rate(P) * days / math.log(10.0)


def spectral_gap(J: np.ndarray) -> float:
    """|Re lambda|_min / |Re lambda|_max: the singular-perturbation eps."""
    mags = np.abs(np.linalg.eigvals(J).real)
    return float(mags.min() / mags.max())


def _row(phase: str, scenario: str, P: rm.Params, y, days: float,
         predicted: float = float("nan"),
         measured: float = float("nan")) -> dict:
    y = np.asarray(y, dtype=float)
    J = jacobian(P, y)
    eig = np.sort(np.linalg.eigvals(J).real)
    T = float(y[0])
    return {
        "phase": phase, "scenario": scenario,
        "T": T, "L": float(y[1]), "I": float(y[2]), "V": float(y[3]),
        **{f"eig{j + 1}": float(eig[j]) for j in range(4)},
        "eps": spectral_gap(J),
        "R": effective_reproduction(P, T),
        "growth": growth_rate(P, T),
        "lambda_L": rm.reservoir_loss_rate(P),
        "predicted_dex": predicted,
        "measured_dex": measured,
    }


def timescale_rows(scenarios=None, days: float = rm.CURE_DAYS) -> list[dict]:
    """Cure and ATI spectrum rows, one pair per scenario.

    The cure row starts where the intervention starts (end of ART); the ATI
    row starts after the cure phase with every knob off, the same parameters
    the phase D integration uses.
    """
    scenarios = rm.SCENARIOS if scenarios is None else scenarios
    rows = []
    for sc in scenarios:
        r = rm.run_scenario(sc)
        y_cure = np.asarray(r["_phaseC"][1])[:, 0]
        measured = math.log10(r["reservoir_on_ART"] / r["reservoir_after_cure"])
        rows.append(_row("cure", sc.name, r["_P_cure"], y_cure, days,
                         predicted=predicted_dex(r["_P_cure"], days),
                         measured=measured))
        P_ati = rm.ati_params(r["_P_cure"])
        rows.append(_row("ATI", sc.name, P_ati, r["_y_after_cure"], days))
    return rows


def write_table(rows: list[dict], name: str = "reservoir_timescales.csv") -> str:
    """Write rows to outputs/<name>; return the path."""
    paths.ensure_dir(paths.OUT)
    out = os.path.join(paths.OUT, name)
    with open(out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDS)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: (f"{row[k]:.6g}" if isinstance(row[k], float)
                                and not math.isnan(row[k]) else row[k])
                             for k in FIELDS})
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--days", type=float, default=rm.CURE_DAYS,
                        help="horizon of the reduction comparison")
    args = parser.parse_args()
    rows = timescale_rows(days=args.days)
    out = write_table(rows)
    print(f"{'phase':5s} {'scenario':18s} {'eps':>9s} {'R':>7s} "
          f"{'growth':>7s} {'lambda_L':>8s} {'pred':>6s} {'meas':>6s}")
    for r in rows:
        meas = "-" if math.isnan(r["measured_dex"]) else f"{r['measured_dex']:.2f}"
        print(f"{r['phase']:5s} {r['scenario']:18s} {r['eps']:9.1e} "
              f"{r['R']:7.3f} {r['growth']:7.3f} {r['lambda_L']:8.4f} "
              f"{r['predicted_dex']:6.2f} {meas:>6s}")
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
