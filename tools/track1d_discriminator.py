#!/usr/bin/env python3
"""Conditional DMS test of the two Track 1d readings: is escape tolerance-gated?

Question: the Track 1d anti-correlation (conserved+exposed positions are
anti-enriched for functional escape) has two readings:
  (a) conserved sites are simply not functional epitopes, or
  (b) conserved sites are escape-constrained - escape there is only possible
      when the mutation is functionally tolerated.
Both predict the marginal anti-correlation, so the discriminator is the
*interaction*: under (b) mutation tolerance should predict escape-hot labels
more strongly at conserved positions; under (a) the association should not
depend on conservation.

Method: BF520 mutation tolerance (median entry effect per HxB2 position) and
per-antibody escape (7 antibodies). Per antibody, escape-hot = top quartile;
stratified AUC within conservation quartiles; interaction = AUC in the
high-conservation half minus the low half, averaged over antibodies. The null
permutes escape labels *jointly* across antibodies within conservation
quartiles (an independent shuffle per antibody is anti-conservative because it
breaks their shared structure).

Usage:
    python tools/track1d_discriminator.py [--permutations 400] [--dataset bf520|tro11]

Outputs:
    outputs/track1d_discriminator_<dataset>.csv
"""
from __future__ import annotations

import argparse
import csv
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src.lib import dms, env, paths, stats  # noqa: E402

N_PERM = 400
SEED = 0
HOT_QUARTILE = 0.75
N_STRATA = 4


def stratified_auc(x, y, strata) -> float:
    """Weighted mean of the within-stratum rank AUC (weights n_pos * n_neg)."""
    num = den = 0.0
    for s in np.unique(strata):
        m = strata == s
        n_pos, n_neg = int(y[m].sum()), int((1 - y[m]).sum())
        if n_pos == 0 or n_neg == 0:
            continue
        num += n_pos * n_neg * stats.rank_auc(x[m], y[m])
        den += n_pos * n_neg
    return num / den if den else float("nan")


def interaction_auc(x, y, cons) -> float:
    """AUC(high conservation) - AUC(low conservation); nan if a half is degenerate."""
    hi, lo = cons >= np.median(cons), cons < np.median(cons)
    if not (0 < y[hi].sum() < hi.sum() and 0 < y[lo].sum() < lo.sum()):
        return float("nan")
    return stats.rank_auc(x[hi], y[hi]) - stats.rank_auc(x[lo], y[lo])


def joint_null(x, ys, cons, n_perm: int = N_PERM, seed: int = SEED) -> np.ndarray:
    """Null of the mean interaction, permuting escape jointly across antibodies."""
    rng = np.random.default_rng(seed)
    strata = pd.qcut(cons, N_STRATA, labels=False, duplicates="drop")
    out = np.empty(n_perm)
    for k in range(n_perm):
        perm = [y.copy() for y in ys]
        for s in np.unique(strata):
            m = np.where(strata == s)[0]
            order = rng.permutation(m)
            for y in perm:
                y[m] = y[order]
        out[k] = np.nanmean([interaction_auc(x, y, cons) for y in perm])
    return out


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
    ap.add_argument("--permutations", type=int, default=N_PERM)
    ap.add_argument("--dataset", choices=("bf520", "tro11"), default="bf520",
                    help="strain whose DMS tables to use (default bf520)")
    args = ap.parse_args()
    paths.ensure_dir(paths.OUT)

    if args.dataset == "tro11":
        repo = dms.ensure_tro11()
        tol = dms.mutation_tolerance(repo)
        esc = dms.tro11_escape_matrix(repo)
    else:
        repo_paths = dms.ensure_repos()
        tol = dms.mutation_tolerance(repo_paths["007"])
        esc = dms.escape_matrix(repo_paths["cd4"])
    uni = env.load_fair_universe().set_index("hxb2_pos")
    df = (esc.join(tol[["median_effect"]])
             .join(uni[["cluster_robustness"]])).dropna()
    x = df["median_effect"].to_numpy()
    cons = df["cluster_robustness"].to_numpy()
    ys = [(df[ab] >= df[ab].quantile(HOT_QUARTILE)).to_numpy().astype(int)
          for ab in esc.columns]
    print(f"common positions {len(df)}, antibodies {len(ys)}")

    rows = []
    for ab, y in zip(esc.columns, ys):
        q = pd.qcut(cons, N_STRATA, labels=False, duplicates="drop")
        rows.append({"antibody": ab, "n": len(df), "n_hot": int(y.sum()),
                     "unconditional_auc": stats.rank_auc(x, y),
                     "stratified_auc": stratified_auc(x, y, q),
                     "interaction": interaction_auc(x, y, cons)})
    obs = float(np.nanmean([r["interaction"] for r in rows]))
    null = joint_null(x, ys, cons, args.permutations)
    p_one = (1 + np.sum(null >= obs)) / (1 + len(null))
    p_two = (1 + np.sum(np.abs(null) >= abs(obs))) / (1 + len(null))
    print(f"{'antibody':10s} {'uncond':>7s} {'strat':>7s} {'inter':>7s}")
    for r in rows:
        print(f"{r['antibody']:10s} {r['unconditional_auc']:7.3f} "
              f"{r['stratified_auc']:7.3f} {r['interaction']:7.3f}")
    print(f"\nmean interaction {obs:+.4f}; joint null {null.mean():+.4f} "
          f"+/- {null.std():.4f}; one-sided p {p_one:.4f}; two-sided p {p_two:.4f}")
    print(f"80% power (one-sided 0.05) needs an interaction of about "
          f"{(1.645 + 0.84) * null.std():.3f}")
    rows.append({"antibody": "MEAN", "n": len(df), "n_hot": "",
                 "unconditional_auc": "", "stratified_auc": "",
                 "interaction": obs})
    rows.append({"antibody": "NULL", "n": args.permutations, "n_hot": "",
                 "unconditional_auc": null.mean(), "stratified_auc": null.std(),
                 "interaction": p_one})
    print(f"wrote {_write_csv(f'track1d_discriminator_{args.dataset}.csv', rows)}")


if __name__ == "__main__":
    main()
