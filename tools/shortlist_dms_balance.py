#!/usr/bin/env python3
"""Cross-track: does subtype balancing improve the vulnerable shortlist on DMS?

Question: Track 1b's vulnerable shortlist comes from a subtype-imbalanced
sample. If equal-group weighting fixes a real bias, the balanced shortlist
should score better against the independent BF520 DMS intolerance/escape
labels of Track 1e.

Model: both shortlists keep exposed fair-universe positions (rel_sasa at the
Track 1b threshold) whose uniform or equal-group identity reaches the
robust-conservation threshold. Membership is scored by rank AUC against the
DMS quartile labels, and the AUC difference against a null that permutes the
labels while holding both shortlists fixed.

Usage:
    python tools/shortlist_dms_balance.py [--permutations 5000]

Outputs:
    outputs/shortlist_dms_balance.csv
"""
import argparse
import csv
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from src import dms_validation as dv  # noqa: E402
from src.lib import dms, env, paths, stats  # noqa: E402
from subtype_balanced_conservation import (  # noqa: E402
    compare_columns, conservation_columns, prepare, read_cached_env)

SEED = 0
N_PERM = 5000


def delta_auc(labels, in_uniform, in_balanced, n_perm=N_PERM, seed=SEED):
    """(AUC uniform, AUC balanced, two-sided permutation p for the difference).

    The predictors are fixed shortlist memberships; only the labels move.
    """
    y = np.asarray(labels, int)
    pu = np.asarray(in_uniform, float)
    pb = np.asarray(in_balanced, float)
    auc_u, auc_b = stats.rank_auc(pu, y), stats.rank_auc(pb, y)
    rng = np.random.default_rng(seed)
    null = np.array([stats.rank_auc(pb, yp) - stats.rank_auc(pu, yp)
                     for yp in (rng.permutation(y) for _ in range(n_perm))])
    p = float((np.abs(null) >= abs(auc_b - auc_u) - 1e-12).mean())
    return auc_u, auc_b, p


def shortlists(db_rows, exposed):
    """(uniform, balanced) position sets at the robust threshold."""
    def pick(key):
        return {r["hxb2_pos"] for r in db_rows
                if exposed.get(r["hxb2_pos"], False)
                and r[key] >= env.ROBUST_THRESH}
    return pick("identity_uniform"), pick("identity_balanced")


def label_auc(name, series, high, uniform, balanced, universe, bal, n_perm):
    """One DMS label row: n, positives and the two AUCs with their p."""
    lab = dv.labels_quartile(series, high=high)
    idx = [p for p in bal if p in lab.index and not np.isnan(lab.get(p, np.nan))]
    y = lab[idx].to_numpy().astype(int)
    auc_u, auc_b, p = delta_auc(y, [p in uniform for p in idx],
                                [p in balanced for p in idx], n_perm)
    return {"test": name, "n": len(idx), "n_pos": int(y.sum()),
            "auc_uniform": round(auc_u, 4), "auc_balanced": round(auc_b, 4),
            "delta": round(auc_b - auc_u, 4), "perm_p": round(p, 4)}


def run(permutations: int = N_PERM, seed: int = SEED) -> list[dict]:
    paths.ensure_dir(paths.OUT)
    seqs = read_cached_env()
    _, ref = env.load_or_fetch_hxb2()
    records, labels = prepare(seqs, ref)
    rows = compare_columns(conservation_columns(records, ref), labels, ref)
    bal = {r["hxb2_pos"]: r for r in rows}

    repo = dms.ensure_repos()
    universe = env.load_fair_universe().set_index("hxb2_pos")
    tol = dms.mutation_tolerance(repo["007"])
    esc = dms.escape_matrix(repo["cd4"])
    U = universe.join(tol, how="left").join(
        pd.DataFrame({"escape_max": esc.max(axis=1)}), how="left")
    exposed = U["rel_sasa"] >= env.EXPOSED_THRESH
    uniform, balanced = shortlists(rows, exposed)
    print("shortlist uniform %d, balanced %d, kept %d"
          % (len(uniform), len(balanced), len(uniform & balanced)))

    out = [label_auc("intolerant", U["median_effect"], False, uniform,
                     balanced, U, bal, permutations),
           label_auc("escape-hot", U["escape_max"], True, uniform,
                     balanced, U, bal, permutations)]
    with open(os.path.join(paths.OUT, "shortlist_dms_balance.csv"), "w",
              newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(out[0]))
        writer.writeheader()
        writer.writerows(out)
    for row in out:
        print("%-11s n=%3d pos=%2d AUC uniform %.3f balanced %.3f "
              "delta %+.3f perm p %.4f" % (
                  row["test"], row["n"], row["n_pos"], row["auc_uniform"],
                  row["auc_balanced"], row["delta"], row["perm_p"]))
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--permutations", type=int, default=N_PERM)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    run(permutations=args.permutations, seed=args.seed)


if __name__ == "__main__":
    main()
