#!/usr/bin/env python3
"""What PSLQ can and cannot identify among the project's computed constants.

Question: Track 3's resistance LP returns float64 values. Which of them are
exactly rational with a denominator small enough for PSLQ to recover from
the float - and where recovery is possible, is it the true value?

Method: for the documented cocktails on the CATNAP working panel, compute
the per-strain Frechet values independently in exact Fraction arithmetic
(ground truth) and run PSLQ on [value, 1] with a rising coefficient budget.
Classify each outcome:
    verified  - recovered rational equals the exact value
    mismatch  - recovered a different rational within tolerance (the float
                cannot distinguish them: never trust a hit on its own)
    candidate - no independent exact value exists (the sharp LP values)
    none      - no relation within the budget
The exact per-strain value is a Fraction with denominator ~1e7, so its
float64 image (16 digits) cannot support coefficient recovery: a0 * 1e-16
already exceeds the tolerance at a0 ~ 1e7. The sharp LP values are small
rationals and are recovered: 248/253 and 252/253 stay candidates (no
independent exact value), while the sharp pessimistic 5317/5727 is
verified against the exact dual certificate in bnab_resistance_lp.

Usage:
    python tools/pslq_project_audit.py [--matrix FILE]
Outputs:
    outputs/pslq_project_audit.csv
        cocktail, metric, float, recovered, exact, status
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
from decimal import Decimal, localcontext
from enum import Enum
from fractions import Fraction

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tools"))

from src.bnab_coverage import THRESHOLD, Panel, resistance_bounds  # noqa: E402
from src.lib import paths  # noqa: E402
from src.lib.pslq import pslq  # noqa: E402

MATRIX = os.path.join(paths.DATA, "catnap", "panel_matrix.csv")
COCKTAILS = ("10E8+VRC07", "10E8+VRC01+PGDM1400")
POINTWISE_KEYS = ("coverage_pessimistic", "coverage_optimistic")
SHARP_KEYS = ("coverage_sharp_pessimistic", "coverage_sharp_optimistic")
BUDGETS = (10**6, 10**8, 10**10, 10**12)
TOL = Decimal("1e-13")
PREC = 80


class Recovery(Enum):
    """What a PSLQ hit means against independent ground truth."""
    VERIFIED = "verified"
    MISMATCH = "mismatch"
    CANDIDATE = "candidate"
    NONE = "none"


def exact_pointwise(panel: Panel, combo,
                    thresh: float = THRESHOLD) -> dict[str, Fraction]:
    """Exact resistance values, independent of bnab_coverage's float path.

    resistance f_i = (measured and not hit) / measured, a missing IC50
    never counting as resistance; each strain's all-fail bracket is the
    Frechet one over its hitters, averaged uniformly. The sharp pessimistic
    coverage is certified by the exact dual in bnab_resistance_lp.
    """
    from bnab_resistance_lp import exact_worst_case

    hit = panel.ic50 < thresh
    measured = np.isfinite(panel.ic50)
    n = len(panel.strains)
    f = []
    for i in range(len(panel.bnabs)):
        m = int(measured[i].sum())
        f.append(Fraction(int((measured[i] & ~hit[i]).sum()), m) if m
                 else Fraction(0))
    pess = opt = Fraction(0)
    for s in range(n):
        hitters = [i for i in combo if hit[i, s]]
        if not hitters:
            continue
        pess += 1 - min(f[i] for i in hitters)
        opt += 1 - max(Fraction(0),
                       sum(f[i] for i in hitters) - (len(hitters) - 1))
    return {"coverage_pessimistic": pess / n,
            "coverage_optimistic": opt / n,
            "coverage_sharp_pessimistic": exact_worst_case(
                panel, combo, f, thresh=thresh)}


def recover(value: float, budgets=BUDGETS, tol: Decimal = TOL,
            prec: int = PREC) -> tuple[int, int] | None:
    """(numerator, denominator) of the first PSLQ hit on [value, 1]."""
    for budget in budgets:
        with localcontext() as ctx:
            ctx.prec = prec
            res = pslq([Decimal(value), Decimal(1)], max_coeff=budget, tol=tol)
        if res.relation is not None:
            den, num = res.relation[0], -res.relation[1]
            return (-num, -den) if den < 0 else (num, den)
    return None


def classify(recovered: tuple[int, int] | None,
             exact: Fraction | None) -> Recovery:
    """Recovery status; a hit is only verified against exact ground truth."""
    if recovered is None:
        return Recovery.NONE
    if exact is None:
        return Recovery.CANDIDATE
    return (Recovery.VERIFIED if Fraction(*recovered) == exact
            else Recovery.MISMATCH)


def run(matrix: str = MATRIX) -> list[dict]:
    from bnab_real_cocktails import working_panel
    from src.bnab_coverage import load_matrix

    panel = working_panel(load_matrix(matrix))
    breadth = np.array([panel.breadth(i) for i in range(len(panel.bnabs))])
    resistance = 1.0 - np.nan_to_num(breadth)
    names = {b: i for i, b in enumerate(panel.bnabs)}
    rows = []
    for label in COCKTAILS:
        combo = tuple(names[a] for a in label.split("+"))
        bounds = resistance_bounds(panel, combo, resistance)
        exact = exact_pointwise(panel, combo)
        for key in POINTWISE_KEYS + SHARP_KEYS:
            value = bounds[key]
            truth = exact.get(key)
            got = recover(value)
            status = classify(got, truth)
            rows.append({"cocktail": label, "metric": key,
                         "float": f"{value:.15f}",
                         "recovered": (f"{got[0]}/{got[1]}" if got else ""),
                         "exact": (str(truth) if truth is not None else ""),
                         "status": status.value})
            print(f"{label:22s} {key:24s} {value:.12f}  "
                  f"pslq {rows[-1]['recovered'] or '-':22s} "
                  f"exact {rows[-1]['exact'] or '-':22s} {status.value}")
    paths.ensure_dir(paths.OUT)
    out = os.path.join(paths.OUT, "pslq_project_audit.csv")
    with open(out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {out}")
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--matrix", default=MATRIX)
    run(ap.parse_args().matrix)


if __name__ == "__main__":
    main()
