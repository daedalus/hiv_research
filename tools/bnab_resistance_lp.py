#!/usr/bin/env python3
"""Exact sharp upper bound on resistance-aware coverage (an LP, not per strain).

Question: `resistance_bounds` reports the per-strain Frechet bound using the
per-bnAb resistance f as the failure probability at *every* strain a bnAb
neutralises. When f is the fraction of circulating strains resistant (one
global marginal per bnAb), the conditional failure probabilities q(i,s) must
average back to f over strains, and the sharp bound on the strain-weighted
mean coverage is a linear program:

    minimise   sum_s w_s z_s
    subject to z_s >= sum_{i in H(s)} q(i,s) - (|H(s)| - 1),  z_s >= 0,
               sum_s w_s q(i,s) = f_i,  0 <= q(i,s) <= 1,
               q(i,s) = 0 when i does not neutralise s,
    sharp upper coverage = 1 - (LP minimum),

because for fixed q the per-strain Frechet bound on P(all hitters fail) is
attained by some joint on that strain. Using q = f at every strain is not
jointly attainable in general (a bnAb that neutralises only part of the
strains must carry all its failures there), so the per-strain value can
exceed this bound. The LP doubles as a feasibility test: f_i cannot exceed
the strain fraction bnAb i actually neutralises.

Usage:
    python tools/bnab_resistance_lp.py [--matrix FILE] [--tag SUFFIX]
Outputs:
    outputs/bnab_resistance_lp[_tag].csv  per documented cocktail:
        per-strain upper, LP sharp upper, feasible
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
from scipy.optimize import linprog

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src.bnab_coverage import THRESHOLD, Panel, resistance_bounds  # noqa: E402
from src.lib import paths  # noqa: E402

# the cocktails the Track 3 ranking documents
COCKTAILS = ("10E8+VRC07", "10E8+VRC01+PGDM1400")


def sharp_upper(panel: Panel, combo, resistance, weights=None,
                thresh: float = THRESHOLD):
    """(sharp LP upper, per-strain upper, feasible) for one combo.

    Minimises the expected all-fail probability over conditional marginals
    q(i,s) that average to the global resistance marginals. ``feasible`` is
    False when some f_i exceeds the strain fraction bnAb i neutralises (no
    joint distribution has those marginals).
    """
    combo = list(combo)
    f = np.asarray(resistance, dtype=float)
    n = len(panel.strains)
    w = np.ones(n) if weights is None else np.asarray(weights, dtype=float)
    w = w / w.sum()
    naive = resistance_bounds(panel, combo, f, weights=w,
                              thresh=thresh)["coverage_optimistic"]
    if not combo:
        return 0.0, naive, True

    hit = panel.ic50[combo] < thresh            # (k, n)
    k = len(combo)
    nv = k * n + n                             # q block, z block
    c = np.concatenate([np.zeros(k * n), w])

    a_ub, b_ub = [], []
    for s in range(n):
        row = np.zeros(nv)
        row[k * n + s] = -1.0                   # z_s on the left
        for i in range(k):
            if hit[i, s]:
                row[i * n + s] = 1.0            # - sum q + z >= -(k_s - 1)
        a_ub.append(row)
        b_ub.append(hit[:, s].sum() - 1.0 if hit[:, s].any() else 0.0)

    a_eq, b_eq = [], []
    for i in range(k):
        row = np.zeros(nv)
        row[i * n:(i + 1) * n] = w
        a_eq.append(row)
        b_eq.append(f[combo[i]])

    bounds = [(0.0, 1.0 if hit[i, s] else 0.0) for i in range(k) for s in range(n)]
    bounds += [(0.0, None)] * n
    res = linprog(c, A_ub=np.array(a_ub), b_ub=np.array(b_ub),
                  A_eq=np.array(a_eq), b_eq=np.array(b_eq), bounds=bounds,
                  method="highs")
    if res.status != 0:
        return float("nan"), naive, False
    return 1.0 - float(res.fun), naive, True


def main() -> None:
    import pandas as pd

    from bnab_real_cocktails import MATRIX, working_panel
    from src.bnab_coverage import load_matrix

    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--matrix", default=MATRIX,
                    help="CATNAP panel matrix (default: the 2025 release)")
    ap.add_argument("--tag", default="", help="suffix for the output file name")
    args = ap.parse_args()

    paths.ensure_dir(paths.OUT)
    panel = working_panel(load_matrix(args.matrix))
    breadth = np.array([panel.breadth(i) for i in range(len(panel.bnabs))])
    resistance = 1.0 - np.nan_to_num(breadth)
    names = {b: i for i, b in enumerate(panel.bnabs)}

    rows = []
    for label in COCKTAILS:
        members = [a for a in label.split("+") if a in names]
        if len(members) != len(label.split("+")):
            print(f"{label}: not in the working panel")
            continue
        combo = tuple(names[a] for a in members)
        sharp, naive, feasible = sharp_upper(panel, combo, resistance)
        rows.append({"combo": label, "per_strain_upper": round(naive, 6),
                     "lp_sharp_upper": round(sharp, 6), "feasible": feasible})
        print(f"{label}: per-strain {naive:.6f}  LP sharp {sharp:.6f}  "
              f"feasible {feasible}")

    out = os.path.join(paths.OUT, f"bnab_resistance_lp{args.tag}.csv")
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
