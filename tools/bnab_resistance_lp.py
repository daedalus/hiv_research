#!/usr/bin/env python3
"""Sharp mean resistance bounds for the documented cocktails (LP in the library).

Question: `resistance_bounds` reports the per-strain Frechet values using the
per-bnAb resistance f as the conditional failure probability at *every* strain
a bnAb neutralises. When f is one global marginal per bnAb, the conditional
probabilities q(i, s) must average back to f over strains, and only a bnAb
that neutralises a strain can fail there. The sharp bracket on the
strain-weighted mean coverage over every joint distribution consistent with
those constraints is a linear program (`bnab_coverage.sharp_mean_coverage`):
the per-strain optimistic value is not jointly attainable in general.

This tool prints both the per-strain values and the sharp LP bracket for the
documented Track 3 cocktails.

Usage:
    python tools/bnab_resistance_lp.py [--matrix FILE] [--tag SUFFIX]
Outputs:
    outputs/bnab_resistance_lp[_tag].csv  per documented cocktail:
        per-strain pessimistic/optimistic, LP sharp pessimistic/optimistic,
        exact worst-case coverage (a certified Fraction), feasible
"""
from __future__ import annotations

import argparse
import itertools
import os
import sys
from fractions import Fraction

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src.bnab_coverage import THRESHOLD, load_matrix, resistance_bounds  # noqa: E402
from src.lib import paths  # noqa: E402

# the cocktails the Track 3 ranking documents
COCKTAILS = ("10E8+VRC07", "10E8+VRC01+PGDM1400")


def _solve_exact(matrix, rhs):
    """Gauss-Jordan solution over Fractions; None when the system is singular."""
    rows = [[Fraction(v) for v in r] + [Fraction(b)]
            for r, b in zip(matrix, rhs)]
    n = len(rows)
    for col in range(n):
        pivot = next((r for r in range(col, n) if rows[r][col] != 0), None)
        if pivot is None:
            return None
        rows[col], rows[pivot] = rows[pivot], rows[col]
        lead = rows[col][col]
        rows[col] = [v / lead for v in rows[col]]
        for r in range(n):
            if r != col and rows[r][col] != 0:
                factor = rows[r][col]
                rows[r] = [a - factor * b for a, b in zip(rows[r], rows[col])]
    return [row[-1] for row in rows]


def _hit_types(hit, w):
    """Distinct hit indicators, their total strain weights, and unhit weight."""
    n = hit.shape[1]
    types = sorted({tuple(int(v) for v in hit[:, s]) for s in range(n)
                    if hit[:, s].any()})
    w_types = [sum(w[s] for s in range(n)
                   if tuple(int(v) for v in hit[:, s]) == d) for d in types]
    w_empty = sum(w[s] for s in range(n) if not hit[:, s].any())
    return types, w_types, w_empty


def _dual_value(lam, f, types, w_types, w_empty):
    """g(lam) = f.lam + sum_d w_d max(0, 1 - d.lam) + w_empty (an upper bound)."""
    total = sum(fi * li for fi, li in zip(f, lam))
    for d, wd in zip(types, w_types):
        sig = sum(li for di, li in zip(d, lam) if di)
        if sig < 1:
            total += wd * (1 - sig)
    return total + w_empty


def _min_dual(f, types, w_types, w_empty):
    """Minimum of the convex piecewise-linear dual g over the orthant.

    Complete vertex enumeration: a minimiser lies in the box
    lam_i <= U/f_i (g >= f.lam), or lam_i <= 1 when f_i = 0 (g is constant
    beyond), and on a vertex of the arrangement of {lam_i = 0,
    lam_i = bound, d.lam = 1}.
    """
    k = len(f)

    def g(lam):
        return _dual_value(lam, f, types, w_types, w_empty)

    def unit(i):
        return [Fraction(1) if j == i else Fraction(0) for j in range(k)]

    upper = min([g([Fraction(0)] * k)] + [g(unit(i)) for i in range(k)])
    bounds = [upper / fi if fi else Fraction(1) for fi in f]
    hyper = [(unit(i), Fraction(0)) for i in range(k)]
    hyper += [(unit(i), bounds[i]) for i in range(k)]
    hyper += [(d, Fraction(1)) for d in types]
    best = upper
    for choice in itertools.combinations(range(len(hyper)), k):
        lam = _solve_exact([hyper[c][0] for c in choice],
                           [hyper[c][1] for c in choice])
        if lam is None or any(v < 0 for v in lam):
            continue
        if any(v > bounds[i] for i, v in enumerate(lam)):
            continue
        best = min(best, g(lam))
    return best


def exact_worst_case(panel, combo, resistance, weights=None,
                     thresh: float = THRESHOLD):
    """Exact sharp worst-case coverage as a Fraction, or None if infeasible.

    The dual of the worst-case LP (maximise P(all hitters fail)) is

        min over lam >= 0 of  g(lam) = sum_i f_i lam_i
                 + sum_s w_s max(0, 1 - sum_{i hits s} lam_i),

    so every lam certifies P(all fail) <= g(lam), and the exact minimum of g
    (see _min_dual) is the exact worst-case coverage by strong duality.
    Practical for k <= 4; the LP stays the fast path.
    """
    combo = list(combo)
    if not combo:
        return Fraction(0)
    f_all = [Fraction(v) for v in resistance]
    f = [f_all[i] for i in combo]
    n = len(panel.strains)
    w = ([Fraction(1, n)] * n if weights is None
         else [Fraction(v) for v in weights])
    total = sum(w)
    w = [v / total for v in w]
    hit = panel.ic50[combo] < thresh
    if any(fi > sum(ws for ws, h in zip(w, hit[i]) if h) for i, fi in enumerate(f)):
        return None                       # no joint has these marginals
    types, w_types, w_empty = _hit_types(hit, w)
    return 1 - _min_dual(f, types, w_types, w_empty)


def main() -> None:
    import pandas as pd

    from bnab_real_cocktails import MATRIX, working_panel

    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--matrix", default=MATRIX,
                    help="CATNAP panel matrix (default: the 2025 release)")
    ap.add_argument("--tag", default="", help="suffix for the output file name")
    args = ap.parse_args()

    paths.ensure_dir(paths.OUT)
    panel = working_panel(load_matrix(args.matrix))
    breadth = np.array([panel.breadth(i) for i in range(len(panel.bnabs))])
    resistance = 1.0 - np.nan_to_num(breadth)
    hit = panel.ic50 < THRESHOLD
    measured = np.isfinite(panel.ic50)
    names = {b: i for i, b in enumerate(panel.bnabs)}

    rows = []
    for label in COCKTAILS:
        members = [a for a in label.split("+") if a in names]
        if len(members) != len(label.split("+")):
            print(f"{label}: not in the working panel")
            continue
        combo = tuple(names[a] for a in members)
        b = resistance_bounds(panel, combo, resistance)
        # exact marginals: a float resistance would enter as its binary value
        exact_resistance = [
            Fraction(int((measured[i] & ~hit[i]).sum()), int(measured[i].sum()))
            if measured[i].any() else Fraction(0)
            for i in range(len(panel.bnabs))]
        exact = exact_worst_case(panel, combo, exact_resistance)
        rows.append({"combo": label,
                     "per_strain_pessimistic": round(b["coverage_pessimistic"], 6),
                     "per_strain_optimistic": round(b["coverage_optimistic"], 6),
                     "lp_sharp_pessimistic": round(b["coverage_sharp_pessimistic"], 6),
                     "lp_sharp_optimistic": round(b["coverage_sharp_optimistic"], 6),
                     "exact_worst_case": "" if exact is None else str(exact),
                     "feasible": b["sharp_feasible"]})
        print(f"{label}: per-strain [{b['coverage_pessimistic']:.6f}, "
              f"{b['coverage_optimistic']:.6f}]  LP sharp "
              f"[{b['coverage_sharp_pessimistic']:.6f}, "
              f"{b['coverage_sharp_optimistic']:.6f}]  "
              f"exact worst {exact}  feasible {b['sharp_feasible']}")

    out = os.path.join(paths.OUT, f"bnab_resistance_lp{args.tag}.csv")
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
