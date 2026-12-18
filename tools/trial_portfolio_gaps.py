#!/usr/bin/env python3
"""Tested-vs-untested gaps in the 2026 HIV trial portfolio.

Cross-tabulates the trials in data/trials_2026.csv by immunogen target and
trial type, then tests whether the empty cells exceed what the target and
type marginals predict: type labels are permuted (fixed marginals, seeded)
and the empty-cell count is compared empirically. A low p would mean the
portfolio avoids or concentrates certain target x type combinations beyond
its overall skew; a high p means the gaps are only the marginals.

Usage:
    python tools/trial_portfolio_gaps.py [--permutations 2000]
Outputs:
    outputs/trial_portfolio_gaps.csv   per target x type cell counts
    stdout: the empty-cell test
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src.lib import paths  # noqa: E402

TRIALS = os.path.join(paths.DATA, "trials_2026.csv")
SEED = 0


def empty_cells(targets: pd.Series, types: pd.Series) -> int:
    return int((pd.crosstab(targets, types) == 0).sum().sum())


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--permutations", type=int, default=2000)
    args = ap.parse_args()
    paths.ensure_dir(paths.OUT)
    df = pd.read_csv(TRIALS)
    table = pd.crosstab(df["target"], df["type"])
    table.to_csv(os.path.join(paths.OUT, "trial_portfolio_gaps.csv"))
    observed = int((table == 0).sum().sum())

    rng = np.random.default_rng(SEED)
    types = df["type"].to_numpy()
    null = np.array([
        empty_cells(df["target"], rng.permutation(types))
        for _ in range(args.permutations)])
    print(f"{len(df)} trials, {table.shape[0]} targets x {table.shape[1]} types; "
          f"empty cells {observed} of {table.size}")
    print(f"permutation null: {null.mean():.1f} +/- {null.std():.1f}; "
          f"p(observed <= null) = {(null <= observed).mean():.3f}")
    print("marginals: type", df["type"].value_counts().to_dict())
    print("largest targets:", df["target"].value_counts().head(4).to_dict())


if __name__ == "__main__":
    main()
