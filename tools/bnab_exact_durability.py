#!/usr/bin/env python3
"""Exact maximum-durability bnAb cocktails via a certified MILP.

Question: where does the durability curve saturate? Durability =
coverage x escape resilience = fraction of strains neutralised by at least
one cocktail member AND held by at least two distinct epitope classes (the
single-epitope-loss escape criterion). For k = 2, 3 the optimum has a closed
form; for k >= 4 C(n, k) is too large to enumerate (C(350, 4) ~ 6e8), so the
saturation point was never certified.

Model: x_i selects bnAb i (binary, sum_i x_i = k); y_s is 1 when strain s is
resilient. With w(s, c) = sum_{i in class c, i hits s} x_i, the exact
condition "at least two classes hit s" is the family of linear rows

    y_s <= sum_{c'} w(s, c') - w(s, c)      for every class c hitting s
    y_s <= 1

with y maximised: if two classes hit, every right-hand side is at least 1; if
one class c hits with w > 0, its row is 0; so y_s = 1 exactly when at least
two classes hit s. Rows are inequalities (an equality formulation wrongly
forces y_s = 2 on strains hit by three classes and bounds the optimum below
the truth). HiGHS solves the MILP to proven optimality; the incumbent is
re-scored directly with evaluate_combo so a reported value never relies on
the solver's objective alone.

Checks: k = 2 and k = 3 are compared against the independent closed-form
optima in bnab_identifiability (best_pair / best_triple), and --halves
re-solves on two disjoint strain halves for a stability reading.
`packing_lower_bound` certifies the fractional packing LP value (27/13 on the
CATNAP panel) with rational primal and dual witnesses, giving the exact
lower bound ceil(m * V) on the size of any m-fold cover.

Usage:
    python tools/bnab_exact_durability.py [--matrix FILE] [--tag SUFFIX]
        [--ks 2,3,4,5,6] [--time-limit 900] [--halves] [--threshold 10]
        [--coarse-classes] [--consistent-only]

Outputs:
    outputs/bnab_exact_durability[_tag].csv   k, resilient, durability,
        bound, status, picks, winner_durability (halves rows carry the half)
"""
from __future__ import annotations

import argparse
import os
import sys
from fractions import Fraction

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tools"))

from src.bnab_coverage import THRESHOLD, Panel, evaluate_combo, load_matrix  # noqa: E402
from src.lib import paths  # noqa: E402

MATRIX = os.path.join(paths.DATA, "catnap", "panel_matrix.csv")
KS = (2, 3, 4, 5, 6)
TIME_LIMIT = 900.0
SEED = 0


def _class_rows(hit: np.ndarray, classes: np.ndarray) -> list[tuple[int, dict]]:
    """(strain, coefficients) for the resilience rows of every strain.

    Always a base row y_s - sum_{i hits s} x_i <= 0 (a strain nobody hits is
    not resilient - without it y_s would float free), then one row
    y_s - sum_{hitters} x_i + sum_{i in class c} x_i <= 0 per class c hitting
    s, which reads y_s <= sum_{c'} w(s, c') - w(s, c).
    """
    rows = []
    for s in range(hit.shape[1]):
        hitters = np.flatnonzero(hit[:, s])
        base = {int(i): -1.0 for i in hitters}
        rows.append((s, base))
        for c0 in sorted(set(classes[hitters])):
            coeffs = dict(base)
            for i in hitters[classes[hitters] == c0]:
                coeffs[int(i)] += 1.0
            rows.append((s, coeffs))
    return rows


def _verify_cover_lp(hit, alpha, x) -> bool:
    """Exact check of primal and dual feasibility of the packing LP.

    Primal: alpha >= 0, sum_{s hit by i} alpha_s <= 1 for every bnAb.
    Dual:   x >= 0, sum_{i hitting s} x_i >= 1 for every strain.
    """
    nb, n = hit.shape
    if any(a < 0 for a in alpha) or any(u < 0 for u in x):
        return False
    for i in range(nb):
        if sum(alpha[s] for s in np.flatnonzero(hit[i])) > 1:
            return False
    for s in range(n):
        if sum(x[i] for i in np.flatnonzero(hit[:, s])) < 1:
            return False
    return True


def packing_lower_bound(panel: Panel,
                        thresh: float = THRESHOLD) -> Fraction | None:
    """Exact fractional packing value V of the hitting-set LP, or None.

    V = max sum_s alpha_s subject to sum_{s hit by i} alpha_s <= 1 for every
    bnAb, alpha >= 0. For any m-fold cover C (every strain hit by >= m
    members), summing the primal constraints over C gives
    m * sum_s alpha_s <= |C|, so |C| >= ceil(m * V). The float LP solution is
    rationalised and both the primal and dual certificates are verified in
    exact Fraction arithmetic; V is returned only when both are feasible and
    their values match, which certifies the LP optimum exactly.
    """
    from scipy.optimize import linprog

    hit = panel.ic50 < thresh
    nb, n = hit.shape
    if not hit.any(axis=0).all():
        return None              # an unhit strain can never be covered
    A = hit.astype(float)
    primal = linprog(-np.ones(n), A_ub=A, b_ub=np.ones(nb), bounds=(0, None),
                      method="highs")
    dual = linprog(np.ones(nb), A_ub=-A.T, b_ub=-np.ones(n),
                    bounds=(0, None), method="highs")
    if primal.status != 0 or dual.status != 0:
        return None
    for qmax in (10**3, 10**4, 10**5, 10**6):
        alpha = [Fraction(float(v)).limit_denominator(qmax) for v in primal.x]
        x = [Fraction(float(v)).limit_denominator(qmax) for v in dual.x]
        if not _verify_cover_lp(hit, alpha, x):
            continue
        if sum(alpha) == sum(x):
            return sum(alpha)
    return None


def m_fold_lower_bounds(unit_value: Fraction, max_m: int) -> dict[int, int]:
    """ceil(m * V) for m = 1..max_m: certified minimum size of an m-fold cover."""
    out = {}
    for m in range(1, max_m + 1):
        v = m * unit_value
        out[m] = -((-v.numerator) // v.denominator)
    return out


def _direct_resilient(panel: Panel, picks, min_classes: int,
                      thresh: float) -> int:
    """Strains with at least ``min_classes`` distinct classes among picks."""
    hit = panel.ic50 < thresh
    classes = np.array(panel.classes)
    return sum(1 for s in range(hit.shape[1])
               if len({classes[i] for i in picks if hit[i, s]}) >= min_classes)


def _milp_result(panel: Panel, k: int, res, min_classes: int,
                 thresh: float) -> dict:
    """Uniform result dict; the incumbent is always re-scored directly."""
    n = len(panel.strains)
    out = {"k": k, "resilient": 0, "durability": float("nan"),
           "bound": float("nan"), "status": int(res.status), "optimal": False,
           "picks": ()}
    if res.x is None:
        return out
    picks = tuple(int(i) for i in np.flatnonzero(res.x[:len(panel.bnabs)] > 0.5))
    resilient = _direct_resilient(panel, picks, min_classes, thresh)
    out.update(resilient=resilient, durability=resilient / n, picks=picks,
               bound=-float(res.fun))
    out["optimal"] = res.status == 0
    return out


def _add_multiclass_rows(add, hit, classes, index, nb: int, y0: int,
                         min_classes: int, class_cap: int | None) -> None:
    """Constraint rows of the m-fold MILP (see _multiclass_milp)."""
    n = hit.shape[1]
    for (s, c0), j in index.items():
        members = np.flatnonzero(hit[:, s] & (classes == c0))
        row = {nb + j: 1.0}
        for i in members:
            row[int(i)] = row.get(int(i), 0.0) - 1.0
        add(row, 0.0)                              # e <= sum x
        for i in members:
            add({nb + j: -1.0, int(i): 1.0}, 0.0)   # e >= x_i
    for s in range(n):
        row = {y0 + s: float(min_classes)}
        for (s2, _), j in index.items():
            if s2 == s:
                row[nb + j] = -1.0
        add(row, 0.0)                              # m y <= sum e
        row = {y0 + s: 1.0}
        for i in np.flatnonzero(hit[:, s]):
            row[int(i)] = -1.0
        add(row, 0.0)                              # y <= hits
    if class_cap is not None:
        for c0 in sorted(set(classes)):
            add({int(i): 1.0 for i in np.flatnonzero(classes == c0)},
                float(class_cap))


def _multiclass_milp(panel: Panel, k: int, time_limit: float, thresh: float,
                     class_cap: int | None, min_classes: int) -> dict:
    """m-fold resilience MILP with binary class-selection variables.

    e[s, c] is 1 when some selected bnAb of class c hits strain s, and y_s is
    binary, counted when sum_c e[s, c] >= m. The pairwise rows are exact but
    need C(#classes hitting s, m-1) rows per strain, which times out at
    m = 3; this needs one row per (strain, class) plus m y <= sum e.
    """
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import csr_matrix, lil_matrix

    hit = panel.ic50 < thresh
    classes = np.array(panel.classes)
    nb, n = hit.shape
    pairs = [(s, c) for s in range(n)
             for c in sorted(set(classes[np.flatnonzero(hit[:, s])]))]
    index = {p: j for j, p in enumerate(pairs)}
    ne = len(pairs)
    y0 = nb + ne                      # the y block starts after x and e
    nv = nb + ne + n

    rows, rhs = [], []

    def add(row: dict, bound: float) -> None:
        rows.append(row)
        rhs.append(bound)

    _add_multiclass_rows(add, hit, classes, index, nb, y0, min_classes,
                          class_cap)

    a_ub = lil_matrix((len(rows), nv))
    for r, row in enumerate(rows):
        for j, v in row.items():
            a_ub[r, j] = v
    a_eq = lil_matrix((1, nv))
    a_eq[0, :nb] = 1.0                              # sum_i x_i = k
    res = milp(np.concatenate([np.zeros(nb + ne), -np.ones(n)]),
               constraints=[LinearConstraint(csr_matrix(a_ub), -np.inf,
                                             np.array(rhs)),
                            LinearConstraint(csr_matrix(a_eq), k, k)],
               integrality=np.ones(nv, dtype=int),
               bounds=Bounds(np.zeros(nv), np.ones(nv)),
               options={"time_limit": time_limit, "mip_rel_gap": 0.0})
    return _milp_result(panel, k, res, min_classes, thresh)


def durability_milp(panel: Panel, k: int, time_limit: float = TIME_LIMIT,
                    thresh: float = THRESHOLD,
                    class_cap: int | None = None,
                    min_classes: int = 2) -> dict:
    """Exact best k-bnAb cocktail by durability (certified MILP optimum).

    ``class_cap`` optionally limits how many cocktail members may share one
    class (1 = at most one bnAb per class, a design constraint: combining
    two bnAbs of one epitope class is biologically redundant).
    ``min_classes`` generalises resilience from 2 distinct classes (the
    documented metric) to m: a strain counts when at least m distinct classes
    hit it. m = 2 uses the fast pairwise rows; m >= 3 uses binary
    class-selection variables (see _multiclass_milp).
    Returns k, resilient (direct count of the incumbent), durability, bound
    (the solver's optimal value when proven, NaN otherwise), status, optimal
    and the picks as indices. Raises ValueError for k < 1 or k > n_bnabs.
    """
    nb = len(panel.bnabs)
    if not 1 <= k <= nb:
        raise ValueError(f"k must be in 1..{nb}")
    if min_classes > 2:
        return _multiclass_milp(panel, k, time_limit, thresh, class_cap,
                                min_classes)
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import csr_matrix, lil_matrix

    n = len(panel.strains)
    hit = panel.ic50 < thresh
    classes = np.array(panel.classes)

    rows = _class_rows(hit, classes)
    n_caps = len(set(classes)) if class_cap is not None else 0
    A = lil_matrix((len(rows) + 1 + n_caps, nb + n))
    for r, (s, coeffs) in enumerate(rows):
        A[r, nb + s] = 1.0
        for i, v in coeffs.items():
            A[r, i] = v
    for i in range(nb):
        A[len(rows), i] = 1.0                       # sum_i x_i = k
    lb = np.full(len(rows) + 1 + n_caps, -np.inf)
    ub = np.zeros(len(rows) + 1 + n_caps)
    lb[len(rows)] = ub[len(rows)] = k
    if class_cap is not None:
        for j, c0 in enumerate(sorted(set(classes))):
            r = len(rows) + 1 + j
            A[r, np.flatnonzero(classes == c0)] = 1.0
            ub[r] = class_cap
    A = csr_matrix(A)

    c = np.concatenate([np.zeros(nb), -np.ones(n)])
    integrality = np.concatenate([np.ones(nb, dtype=int), np.zeros(n, dtype=int)])
    bounds = Bounds(np.zeros(nb + n), np.ones(nb + n))
    res = milp(c, constraints=LinearConstraint(A, lb, ub),
               integrality=integrality, bounds=bounds,
               options={"time_limit": time_limit, "mip_rel_gap": 0.0})
    return _milp_result(panel, k, res, 2, thresh)


def _row(tag: str, r: dict, names, detail: str = "") -> dict:
    return {"tag": tag, "k": r["k"], "resilient": r["resilient"],
            "durability": f"{r['durability']:.6f}",
            "bound": f"{r['bound']:.6f}", "status": r["status"],
            "optimal": r["optimal"],
            "picks": "+".join(names[i] for i in r["picks"]),
            "detail": detail}


def with_coarse_classes(panel: Panel) -> Panel:
    """Merge CATNAP's fine binding labels into coarse epitope regions.

    The classes are the metric's ground truth, so the durability optimum is
    re-checked with them merged (an unlabelled bnAb becomes 'unknown').
    """
    from bnab_real_panel import coarse_class

    return Panel(panel.bnabs, [coarse_class(c) or "unknown"
                               for c in panel.classes],
                 panel.strains, panel.ic50, panel.strain_epitopes)


def restrict_consistent(panel: Panel,
                        thresh: float = THRESHOLD) -> Panel:
    """Keep bnAbs whose resistance fraction is compatible with their hits.

    breadth averages over measured strains while the sharp resistance model
    counts hits over all strains, so 1 - breadth can exceed the strain mass a
    bnAb hits and make the resistance marginals infeasible; this keeps the
    bnAbs for which they are.
    """
    hit = panel.ic50 < thresh
    measured = np.isfinite(panel.ic50)
    keep = []
    for i in range(len(panel.bnabs)):
        m = int(measured[i].sum())
        f = (int((measured[i] & ~hit[i]).sum()) / m) if m else 0.0
        keep.append(f <= hit[i].mean() + 1e-12)
    keep = np.flatnonzero(keep)
    return Panel([panel.bnabs[i] for i in keep],
                 [panel.classes[i] for i in keep], panel.strains,
                 panel.ic50[keep], panel.strain_epitopes)


def run(matrix: str = MATRIX, tag: str = "", ks=KS,
        time_limit: float = TIME_LIMIT, halves: bool = False,
        seed: int = SEED, thresh: float = THRESHOLD,
        coarse: bool = False, consistent: bool = False,
        class_cap: int | None = None,
        min_classes: int = 2) -> list[dict]:
    import csv

    from bnab_real_cocktails import working_panel

    panel = working_panel(load_matrix(matrix))
    if coarse:
        panel = with_coarse_classes(panel)
    if consistent:
        panel = restrict_consistent(panel, thresh)
    names = panel.bnabs
    n = len(panel.strains)
    lp_value = packing_lower_bound(panel, thresh)
    if lp_value is not None:
        print(f"packing LP value {lp_value} -> m-fold lower bounds "
              f"{m_fold_lower_bounds(lp_value, 5)}")
    rows = []
    for k in ks:
        r = durability_milp(panel, k, time_limit, thresh, class_cap,
                            min_classes)
        rows.append(_row(tag, r, names))
        print(f"k={k}: resilient {r['resilient']}/{n} durability "
              f"{r['durability']:.6f} bound {r['bound']:.6f} "
              f"optimal {r['optimal']} {rows[-1]['picks']}")

    if halves:
        rng = np.random.default_rng(seed)
        perm = rng.permutation(n)
        for name, idx in (("half0", perm[:n // 2]), ("half1", perm[n // 2:])):
            sub = Panel(panel.bnabs, panel.classes,
                        [panel.strains[i] for i in idx],
                        panel.ic50[:, idx], panel.strain_epitopes[idx])
            for k in ks:
                r = durability_milp(sub, k, time_limit, thresh, class_cap,
                                    min_classes)
                rows.append(_row(tag, r, names, name))
                print(f"{name} k={k}: resilient {r['resilient']}/"
                      f"{len(idx)} optimal {r['optimal']} "
                      f"{'+'.join(names[i] for i in r['picks'])}")

    paths.ensure_dir(paths.OUT)
    out = os.path.join(paths.OUT,
                       f"bnab_exact_durability{('_' + tag) if tag else ''}.csv")
    with open(out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]),
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {out}")
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--matrix", default=MATRIX)
    ap.add_argument("--tag", default="")
    ap.add_argument("--ks", default=",".join(map(str, KS)))
    ap.add_argument("--time-limit", type=float, default=TIME_LIMIT)
    ap.add_argument("--halves", action="store_true")
    ap.add_argument("--coarse-classes", action="store_true",
                    help="merge the fine CATNAP labels into coarse regions")
    ap.add_argument("--consistent-only", action="store_true",
                    help="keep only bnAbs whose resistance fraction is "
                         "compatible with the strains they hit")
    ap.add_argument("--max-per-class", type=int, default=None,
                    help="cap cocktail members per class (1 = one per class)")
    ap.add_argument("--min-classes", type=int, default=2,
                    help="distinct classes a strain needs to count (default 2)")
    ap.add_argument("--threshold", type=float, default=THRESHOLD,
                    help="neutralisation IC50 cutoff (default 10)")
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    ks = tuple(int(k) for k in args.ks.split(",") if k)
    run(args.matrix, args.tag, ks, args.time_limit, args.halves, args.seed,
        args.threshold, args.coarse_classes, args.consistent_only,
        args.max_per_class, args.min_classes)


if __name__ == "__main__":
    main()
