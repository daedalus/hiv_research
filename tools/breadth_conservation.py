#!/usr/bin/env python3
"""Track 1d/3 - does conservation at a bnAb's functional epitope predict its breadth?

Question: the repository's central heuristic is that conserved + exposed
positions are vulnerable. Tracks 1c-1g tested it at the position level and
failed. At the bnAb level the question is different: is a bnAb broader when the
positions its escape model relies on are more conserved?

Model: for each bNAb-ReP antibody, take its top feature-importance HxB2
positions (the functional epitope), average HxB2 fractional identity there
from the Track 1 conservation table, and rank-correlate with CATNAP breadth
(fraction of measured strains with IC50 below threshold). Breadth is measured
on a different dataset, so the only shared quantity is the epitope's
conservation. The null permutes breadth across antibodies; a bootstrap over
antibodies gives an interval.

Usage:
    python tools/breadth_conservation.py [--top 20] [--permutations 10000]

Outputs:
    outputs/breadth_conservation.csv
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.lib import paths, stats  # noqa: E402

import bnab_real_panel as br  # noqa: E402
from bnab_real_panel import load_panel  # noqa: E402

FI_DIR = os.path.join(paths.DATA, "bNAb-ReP", "feature_importance")
CONS_PATH = os.path.join(paths.OUT, "env_vulnerability.csv")
TOP = 20
N_PERM = 10000
N_BOOT = 2000
SEED = 0


def fi_positions(path: str, top: int = TOP) -> list[int]:
    """Top-HxB2 positions from a feature-importance CSV (insertion codes dropped)."""
    fi = pd.read_csv(path).sort_values("importance", ascending=False)
    pos = fi["HXB2no"].astype(str).str.extract(r"^(\d+)")[0].dropna().astype(int)
    return pos.head(top).tolist()


def load_table(fi_dir: str = FI_DIR, top: int = TOP) -> pd.DataFrame:
    """bnAb, CATNAP breadth and mean conservation over the top FI positions."""
    panel = load_panel()
    measured, hit = panel.measured(), panel.ic50 < br.THRESHOLD
    vuln = pd.read_csv(CONS_PATH).set_index("hxb2_pos")
    rows = []
    for name in sorted(os.listdir(fi_dir)):
        ab = name.removesuffix("_finalFeatureImportance.csv")
        i = panel.bnabs.index(ab) if ab in panel.bnabs else None
        if i is None or not measured[i].any():
            continue
        positions = fi_positions(os.path.join(fi_dir, name), top)
        cons = vuln["frac_identical"].reindex(positions).dropna()
        if len(cons) < top // 2:
            continue
        rows.append({"bnab": ab,
                     "breadth": float(hit[i][measured[i]].mean()),
                     "n_measured": int(measured[i].sum()),
                     "conservation_top": float(cons.mean())})
    return pd.DataFrame(rows)


def permutation_p(table: pd.DataFrame, n_perm: int = N_PERM, seed: int = SEED) -> float:
    """Two-sided p for the breadth-conservation Spearman under shuffled breadth."""
    observed = stats.spearman(table["conservation_top"], table["breadth"])
    rng = np.random.default_rng(seed)
    values = table["breadth"].to_numpy()
    hits = 0
    for _ in range(n_perm):
        perm = rng.permutation(values)
        rho = stats.spearman(table["conservation_top"], perm)
        hits += abs(rho) >= abs(observed)
    return (1 + hits) / (1 + n_perm)


def bootstrap_ci(table: pd.DataFrame, n_boot: int = N_BOOT,
                 seed: int = SEED) -> tuple[float, float]:
    """Percentile interval for the Spearman, resampling antibodies."""
    rng = np.random.default_rng(seed)
    n = len(table)
    rhos = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        sub = table.iloc[idx]
        rho = stats.spearman(sub["conservation_top"], sub["breadth"])
        if np.isfinite(rho):
            rhos.append(rho)
    return float(np.percentile(rhos, 2.5)), float(np.percentile(rhos, 97.5))


def run(top: int = TOP, permutations: int = N_PERM, seed: int = SEED) -> None:
    paths.ensure_dir(paths.OUT)
    table = load_table(top=top)
    table.to_csv(os.path.join(paths.OUT, "breadth_conservation.csv"), index=False)
    rho = stats.spearman(table["conservation_top"], table["breadth"])
    lo, hi = bootstrap_ci(table, seed=seed)
    p = permutation_p(table, permutations, seed)
    print(f"{len(table)} bnAbs: Spearman(conservation of functional epitope, CATNAP breadth)"
          f" = {rho:+.3f} [{lo:+.3f}, {hi:+.3f}], permutation p = {p:.4f}")
    print(f"breadth range {table['breadth'].min():.2f}-{table['breadth'].max():.2f}, "
          f"n_measured median {int(table['n_measured'].median())}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--top", type=int, default=TOP)
    ap.add_argument("--permutations", type=int, default=N_PERM)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    run(top=args.top, permutations=args.permutations, seed=args.seed)


if __name__ == "__main__":
    main()
