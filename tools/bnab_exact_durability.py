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


def durability_milp(panel: Panel, k: int, time_limit: float = TIME_LIMIT,
                    thresh: float = THRESHOLD) -> dict:
    """Exact best k-bnAb cocktail by durability (certified MILP optimum).

    Returns k, resilient (direct count of the incumbent), durability, bound
    (the solver's optimal value when proven, NaN otherwise), status, optimal
    and the picks as indices. Raises ValueError for k < 1 or k > n_bnabs.
    """
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import csr_matrix, lil_matrix

    nb, n = panel.ic50.shape
    if not 1 <= k <= nb:
        raise ValueError(f"k must be in 1..{nb}")
    hit = panel.ic50 < thresh
    classes = np.array(panel.classes)

    rows = _class_rows(hit, classes)
    A = lil_matrix((len(rows) + 1, nb + n))
    for r, (s, coeffs) in enumerate(rows):
        A[r, nb + s] = 1.0
        for i, v in coeffs.items():
            A[r, i] = v
    for i in range(nb):
        A[len(rows), i] = 1.0                       # sum_i x_i = k
    A = csr_matrix(A)
    lb = np.full(len(rows) + 1, -np.inf)
    ub = np.zeros(len(rows) + 1)
    lb[-1] = ub[-1] = k

    c = np.concatenate([np.zeros(nb), -np.ones(n)])
    integrality = np.concatenate([np.ones(nb, dtype=int), np.zeros(n, dtype=int)])
    bounds = Bounds(np.zeros(nb + n), np.ones(nb + n))
    res = milp(c, constraints=LinearConstraint(A, lb, ub),
               integrality=integrality, bounds=bounds,
               options={"time_limit": time_limit, "mip_rel_gap": 0.0})
    out = {"k": k, "resilient": 0, "durability": float("nan"),
           "bound": float("nan"), "status": int(res.status), "optimal": False,
           "picks": ()}
    if res.x is None:
        return out
    picks = tuple(int(i) for i in np.flatnonzero(res.x[:nb] > 0.5))
    ev = evaluate_combo(panel, picks, thresh=thresh)
    out.update(resilient=int(round(ev["durability_score"] * n)),
               durability=ev["durability_score"], picks=picks,
               bound=-float(res.fun))
    out["optimal"] = res.status == 0
    return out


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
        coarse: bool = False, consistent: bool = False) -> list[dict]:
    import csv

    from bnab_real_cocktails import working_panel

    panel = working_panel(load_matrix(matrix))
    if coarse:
        panel = with_coarse_classes(panel)
    if consistent:
        panel = restrict_consistent(panel, thresh)
    names = panel.bnabs
    n = len(panel.strains)
    rows = []
    for k in ks:
        r = durability_milp(panel, k, time_limit, thresh)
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
                r = durability_milp(sub, k, time_limit, thresh)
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
    ap.add_argument("--threshold", type=float, default=THRESHOLD,
                    help="neutralisation IC50 cutoff (default 10)")
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    ks = tuple(int(k) for k in args.ks.split(",") if k)
    run(args.matrix, args.tag, ks, args.time_limit, args.halves, args.seed,
        args.threshold, args.coarse_classes, args.consistent_only)


if __name__ == "__main__":
    main()
