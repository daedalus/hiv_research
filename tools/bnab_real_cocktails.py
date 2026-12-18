#!/usr/bin/env python3
"""Real-panel bnAb cocktail ranking with resistance, regional and held-out checks.

Runs the Track 3 coverage optimisation on the real CATNAP matrix
(data/catnap/panel_matrix.csv: 927 bnAbs x 2354 strains, 4.5% measured).
Missing IC50s stay missing: they never count as resistance (see
src/bnab_coverage.evaluate_combo).

Documented panel rule (the matrix is too sparse and too large for exhaustive
search over everything):
  - bnAb kept if measured on >= MIN_BNAB_STRAINS strains;
  - strain kept if measured for >= MIN_STRAIN_BNABS bnAbs;
  - per-k candidate pool = bnAbs sorted by breadth on the working panel,
    taking the longest prefix with C(pool, k) <= SEARCH_BUDGET (so k=2 uses
    the whole filtered set and k=4 a smaller, documented prefix).
The ranking score is src.bnab_coverage's durability_score (coverage x
escape resilience); the Pareto front is over coverage and durability,
approximated by the top KEEP_BY_DURABILITY combos.

Challenge pass on every top cocktail:
  - resistance bounds (optimistic/pessimistic) with per-bnAb resistance =
    1 - breadth on the working panel;
  - regional coverage per virus subtype (CATNAP viruses.txt metadata);
  - neutralisation-threshold sensitivity (1, 10, 100 ug/mL);
  - held-out strains: rank on a seeded half of the strains (HOLDOUT_POOL
    bnAbs by breadth, so the repetitions stay cheap), evaluate on the other
    half against the best single bnAb and the best of the train top-100
    combos (a lower bound on the oracle).

Usage:
    python tools/bnab_real_cocktails.py [--splits 5] [--matrix FILE]
        [--viruses FILE] [--tag SUFFIX] [--probe "AB+AB,..."]
    (e.g. the 2020 release:
     --matrix data/catnap/2020/panel_matrix.csv
     --viruses data/catnap/2020/raw/2020_viruses.txt --tag 2020
     --probe "10E8+VRC07,10E8+VRC01+PGDM1400")
Outputs:
    outputs/bnab_real_cocktails[_tag].csv       top cocktails per k with all checks
    outputs/bnab_real_cocktail_pareto[_tag].csv  Pareto front per k
"""
from __future__ import annotations

import argparse
import heapq
import itertools
import math
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src.bnab_coverage import (  # noqa: E402
    THRESHOLD, evaluate_combo, load_matrix, resistance_bounds)
from src.lib import paths  # noqa: E402

MATRIX = os.path.join(paths.DATA, "catnap", "panel_matrix.csv")
VIRUSES = os.path.join(paths.DATA, "catnap", "raw", "viruses.txt")
MIN_BNAB_STRAINS = 100
MIN_STRAIN_BNABS = 50
SEARCH_BUDGET = 5_000_000
KEEP_BY_DURABILITY = 200
TOP_PER_K = 5
HOLDOUT_POOL = 40
THRESHOLDS = (1.0, 10.0, 100.0)


def working_panel(panel):
    """Apply the documented measurement filters (two passes).

    A bnAb that passes the first filter can still have no measurement among
    the kept strains, so bnAbs are re-filtered on the strain subset.
    """
    measured = panel.measured()
    keep_ab = measured.sum(axis=1) >= MIN_BNAB_STRAINS
    keep_st = measured[keep_ab].sum(axis=0) >= MIN_STRAIN_BNABS
    keep_ab &= measured[:, keep_st].sum(axis=1) >= MIN_BNAB_STRAINS
    return type(panel)(
        [b for b, k in zip(panel.bnabs, keep_ab) if k],
        [c for c, k in zip(panel.classes, keep_ab) if k],
        [s for s, k in zip(panel.strains, keep_st) if k],
        panel.ic50[np.ix_(keep_ab, keep_st)],
        panel.strain_epitopes[keep_st])


def pool_size(n_bnabs, k, budget=SEARCH_BUDGET):
    """Longest prefix with C(prefix, k) <= budget."""
    size = k
    while size < n_bnabs and math.comb(size + 1, k) <= budget:
        size += 1
    return size


def combo_stats(hit, class_idx, combo):
    """(coverage, escape resilience) for one combo, vectorised over strains."""
    hits = hit[list(combo)]                       # (k, n_strains)
    covered = hits.any(axis=0)
    n_cov = int(covered.sum())
    if n_cov == 0:
        return 0.0, 1.0
    classes = class_idx[list(combo)]
    distinct = np.zeros(hit.shape[1], dtype=int)
    for c in np.unique(classes):
        distinct += hits[classes == c].any(axis=0)
    fragile = covered & (distinct <= 1)
    return n_cov / hit.shape[1], 1.0 - fragile.sum() / n_cov


def rank(panel, pool, k, thresh=THRESHOLD):
    """Top combos by durability (heap-bounded) and their Pareto front."""
    hit = panel.ic50 < thresh
    names = {c: i for i, c in enumerate(sorted(set(panel.classes)))}
    class_idx = np.array([names[c] for c in panel.classes])

    def scored():
        for combo in itertools.combinations(pool, k):
            coverage, resilience = combo_stats(hit, class_idx, combo)
            yield coverage * resilience, coverage, resilience, combo

    rows = heapq.nlargest(KEEP_BY_DURABILITY, scored())
    rows.sort(reverse=True)
    front, best = [], -1.0
    for row in sorted(rows, key=lambda r: -r[1]):   # by coverage
        if row[0] > best:
            front.append(row)
            best = row[0]
    return rows, front


def subtype_of(panel, viruses_path=VIRUSES):
    """Virus subtype per working strain from the CATNAP viruses table."""
    meta = pd.read_csv(viruses_path, sep="\t", dtype=str)
    name_col, sub_col = meta.columns[0], "Subtype"
    table = dict(zip(meta[name_col].str.strip(), meta[sub_col].str.strip()))
    return np.array([table.get(s, "unknown") for s in panel.strains])


def check_combo(panel, combo, resistance, subtypes, thresh=THRESHOLD):
    """All challenge measurements for one combo."""
    out = {}
    for t in THRESHOLDS:
        ev = evaluate_combo(panel, combo, thresh=t)
        out[f"coverage_{t:g}"] = round(ev["coverage"], 4)
        out[f"resilience_{t:g}"] = round(ev["escape_resilience"], 4)
    bounds = resistance_bounds(panel, combo, resistance, thresh=thresh)
    out["coverage_sensitive"] = round(bounds["coverage_sensitive"], 4)
    out["coverage_optimistic"] = round(bounds["coverage_optimistic"], 4)
    out["coverage_pessimistic"] = round(bounds["coverage_pessimistic"], 4)
    ic = panel.ic50[list(combo)]
    covered = (ic < thresh).any(axis=0)
    measured = np.isfinite(ic).any(axis=0)
    for sub in np.unique(subtypes):
        idx = (subtypes == sub) & measured
        if idx.sum() >= 5:
            out[f"cov_{sub}"] = round(float(covered[idx].mean()), 4)
            out[f"n_{sub}"] = int(idx.sum())
    return out


def held_out(panel, k, splits, rng, thresh=THRESHOLD):
    """Rank on half the strains, evaluate the pick on the other half."""
    n = len(panel.strains)
    hit = panel.ic50 < thresh
    breadth = np.array([panel.breadth(i, thresh) for i in range(len(panel.bnabs))])
    pool = np.argsort(-breadth)[:HOLDOUT_POOL]
    names = {c: i for i, c in enumerate(sorted(set(panel.classes)))}
    class_idx = np.array([names[c] for c in panel.classes])
    train_cov, test_cov, single, oracle = [], [], [], []
    for _ in range(splits):
        perm = rng.permutation(n)
        test = perm[n // 2:]
        train = perm[: n // 2]
        ranked = heapq.nlargest(
            100, ((*combo_stats(hit[:, train], class_idx, c), c)
                  for c in itertools.combinations(pool, k)))
        ranked.sort(reverse=True)
        combo = ranked[0][2]
        train_cov.append(ranked[0][0])
        test_cov.append(float(hit[np.ix_(combo, test)].any(axis=0).mean()))
        best_single = int(np.argmax(breadth))
        single.append(float(hit[best_single, test].mean()))
        oracle.append(max(float(hit[np.ix_(c, test)].any(axis=0).mean())
                          for _, _, c in ranked))
    return {"heldout_train_cov": round(float(np.mean(train_cov)), 4),
            "heldout_test_cov": round(float(np.mean(test_cov)), 4),
            "heldout_best_single": round(float(np.mean(single)), 4),
            "heldout_oracle_lb": round(float(np.mean(oracle)), 4)}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--splits", type=int, default=5)
    ap.add_argument("--matrix", default=MATRIX,
                    help="CATNAP panel matrix (default: the 2025 release)")
    ap.add_argument("--viruses", default=VIRUSES,
                    help="CATNAP viruses metadata table")
    ap.add_argument("--tag", default="",
                    help="suffix for the output file names (e.g. 2020)")
    ap.add_argument("--probe", default="",
                    help="comma-separated combos (bnAb+bnAb) to evaluate "
                         "with the full check pass, e.g. the winners of "
                         "the other release")
    args = ap.parse_args()
    paths.ensure_dir(paths.OUT)
    rng = np.random.default_rng(0)

    panel = working_panel(load_matrix(args.matrix))
    print(f"panel {len(panel.bnabs)} bnAbs x {len(panel.strains)} strains; "
          f"measured {int(panel.measured().sum())} cells")
    breadth = np.array([panel.breadth(i) for i in range(len(panel.bnabs))])
    if np.isnan(breadth).any():
        raise SystemExit("working panel still has bnAbs with no measurements")
    order = np.argsort(-breadth)
    resistance = 1.0 - breadth
    subtypes = subtype_of(panel, args.viruses)

    rows, pareto = [], []
    for k in (2, 3, 4):
        size = pool_size(len(panel.bnabs), k)
        pool = order[:size]
        ranked, front = rank(panel, pool, k)
        print(f"k={k}: pool {size}, {math.comb(size, k)} combos; "
              f"best coverage {ranked[0][1]:.4f}, durability {ranked[0][0]:.4f}")
        for entry in front[:TOP_PER_K]:
            pareto.append({"k": k, "coverage": round(entry[1], 4),
                           "durability": round(entry[0], 4),
                           "combo": "+".join(panel.bnabs[i] for i in entry[3])})
        for rank_i, (dur, cov, resil, combo) in enumerate(ranked[:TOP_PER_K], 1):
            row = {"k": k, "rank": rank_i,
                   "combo": "+".join(panel.bnabs[i] for i in combo),
                   "coverage": round(cov, 4), "durability": round(dur, 4),
                   "resilience": round(resil, 4)}
            row.update(check_combo(panel, combo, resistance, subtypes))
            if rank_i == 1:
                row.update(held_out(panel, k, args.splits, rng))
            rows.append(row)

    # probes: combos from the other release, evaluated with the same checks
    names = {b: i for i, b in enumerate(panel.bnabs)}
    for probe in (s for s in args.probe.split(",") if s):
        members = probe.split("+")
        if any(m not in names for m in members):
            print(f"probe {probe}: not in the working panel")
            continue
        combo = tuple(names[m] for m in members)
        ev = evaluate_combo(panel, combo)
        row = {"k": len(combo), "rank": "probe", "combo": probe,
               "coverage": round(ev["coverage"], 4),
               "durability": round(ev["durability_score"], 4),
               "resilience": round(ev["escape_resilience"], 4)}
        row.update(check_combo(panel, combo, resistance, subtypes))
        rows.append(row)
        print(f"probe {probe}: coverage {row['coverage']}, "
              f"resistance [{row['coverage_pessimistic']}, "
              f"{row['coverage_optimistic']}]")

    pd.DataFrame(rows).to_csv(
        os.path.join(paths.OUT, f"bnab_real_cocktails{args.tag}.csv"), index=False)
    pd.DataFrame(pareto).to_csv(
        os.path.join(paths.OUT, f"bnab_real_cocktail_pareto{args.tag}.csv"), index=False)
    best = pd.DataFrame(rows).iloc[0]
    print(f"\nbest k=2 cocktail: {best['combo']}")
    print(f"  coverage {best['coverage']}, durability {best['durability']}, "
          f"resistance [{best['coverage_pessimistic']}, "
          f"{best['coverage_optimistic']}], held-out {best['heldout_test_cov']} "
          f"(oracle-lb {best['heldout_oracle_lb']}, single bnAb "
          f"{best['heldout_best_single']})")
    print("wrote outputs/bnab_real_cocktails.csv, bnab_real_cocktail_pareto.csv")


if __name__ == "__main__":
    main()
