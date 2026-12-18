#!/usr/bin/env python3
"""Track 3b - does the CATNAP positional profile agree with independent DMS escape?

Question: the class-specific positional overlap is measured on CATNAP
neutralisation. If the per-antibody positional profiles are real escape
positions, they must agree with an independent measurement of the same
antibody's escape - deep mutational scanning on BF520 and TRO.11 Env, which
never enters the CATNAP analysis.

Model: per antibody, the CATNAP profile is the per-HxB2-position adjusted
R^2 of resistance explained by Env allele (bnab_redundancy_mechanism); the
DMS profile is the per-HxB2-position maximum escape_mean over mutations
(dms.escape_matrix, averaged across strains when an antibody was scanned
more than once). Agreement is the Spearman correlation over positions both
measure. The null is the cross-antibody pairing: every CATNAP profile against
every other antibody's DMS profile, with a seeded label permutation.

Usage:
    dms_catnap_profile_validation.py [--permutations 10000]

Outputs:
    outputs/dms_catnap_profile_validation.csv
"""
import argparse
import csv
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import bnab_redundancy_mechanism as mech  # noqa: E402
import dms_escape_conservation as dec  # noqa: E402
from src.bnab_coverage import load_matrix  # noqa: E402
from src.lib import dms, paths, stats  # noqa: E402

PANEL_PATH = os.path.join(paths.DATA, "catnap", "panel_matrix.csv")
DMS_REPOS = ("007", "cd4", "tro11")
MIN_POSITIONS = 30
K = 20
N_PERM = 10_000
SEED = 0


def dms_profiles(repos: tuple[str, ...] = DMS_REPOS) -> dict[str, pd.Series]:
    """Antibody -> per-HxB2 escape, averaged over strains that scanned it."""
    frames = []
    for repo in repos:
        path = os.path.join(paths.DATA, "dms", repo)
        if not os.path.exists(path):
            continue
        matrix = (dms.escape_matrix(path) if repo != "tro11"
                  else dms.tro11_escape_matrix(path))
        frames.append(matrix)
    if not frames:
        return {}
    out = {}
    for ab in sorted(set().union(*[f.columns for f in frames])):
        series = pd.concat([f[ab] for f in frames if ab in f.columns], axis=1)
        out[ab] = series.mean(axis=1, skipna=True)
    return out


def catnap_profiles(panel, seqs: dict[str, str]) -> dict[str, pd.Series]:
    """Antibody -> per-HxB2 adjusted R^2 of resistance explained by allele."""
    codes, names = mech.alignment_codes(seqs, list(panel.strains))
    index = {s: i for i, s in enumerate(panel.strains)}
    cols = np.array([index[s] for s in names])
    col_hxb2 = mech.hxb2_column_map(seqs, list(panel.strains))
    measured = panel.measured()
    out = {}
    for i in range(len(panel.bnabs)):
        if measured[i].sum() < 200 or not mech.brp.coarse_class(panel.classes[i]):
            continue
        resist = (panel.ic50[i, cols] < mech.THRESHOLD) & measured[i, cols]
        profile = mech.association_profile(resist, measured[i, cols], codes)
        out[panel.bnabs[i]] = to_hxb2(profile, col_hxb2)
    return out


def to_hxb2(profile: np.ndarray, col_hxb2: np.ndarray) -> pd.Series:
    """Column profile -> Series indexed by HxB2 position (mean over columns)."""
    ok = np.isfinite(profile) & np.isfinite(col_hxb2)
    if not ok.any():
        return pd.Series(dtype=float)
    return pd.Series(profile[ok], index=col_hxb2[ok].astype(int)).groupby(level=0).mean()


def profile_rho(a: pd.Series, b: pd.Series,
                min_positions: int = MIN_POSITIONS) -> float:
    """Spearman correlation over positions both profiles measure."""
    shared = a.index.intersection(b.index)
    if len(shared) < min_positions:
        return float("nan")
    return float(stats.spearman(a.reindex(shared).to_numpy(),
                               b.reindex(shared).to_numpy()))


def pair_table(catnap: dict[str, pd.Series], dms_prof: dict[str, pd.Series],
               k: int = K) -> pd.DataFrame:
    """Every CATNAP profile against every DMS profile, labelled same or not."""
    rows = []
    for ab_c, prof_c in catnap.items():
        for ab_d, prof_d in dms_prof.items():
            common = sorted(prof_c.index.intersection(prof_d.index))
            row = {"catnap_ab": ab_c, "dms_ab": ab_d, "same": ab_c == ab_d,
                   "n_positions": len(common),
                   "rho": profile_rho(prof_c, prof_d),
                   "shared": np.nan, "jaccard": np.nan, "p": np.nan}
            if len(common) >= MIN_POSITIONS:
                a = dec.top_set(prof_c.reindex(common), k)
                b = dec.top_set(prof_d.reindex(common), k)
                row.update(shared=len(a & b), jaccard=dec.jaccard(a, b),
                           p=dec.shared_pvalue(len(common), k, len(a & b)))
            rows.append(row)
    return pd.DataFrame(rows)


def contrast(pairs: pd.DataFrame, value: str = "rho",
             permutations: int = N_PERM, seed: int = SEED) -> dict:
    """Mean same-antibody score minus mean cross-antibody score, permutation p."""
    pairs = pairs.dropna(subset=[value])
    same = pairs.loc[pairs["same"], value]
    cross = pairs.loc[~pairs["same"], value]
    if same.empty or cross.empty:
        return {}
    observed = float(same.mean() - cross.mean())
    rng = np.random.default_rng(seed)
    dms_names = pairs["dms_ab"].to_numpy()
    catnap_names = pairs["catnap_ab"].to_numpy()
    rho = pairs[value].to_numpy()
    exceed = 0
    for _ in range(permutations):
        shuffled = dict(zip(sorted(set(dms_names)), rng.permutation(sorted(set(dms_names)))))
        is_same = np.array([catnap_names[i] == shuffled[dms_names[i]]
                            for i in range(len(rho))])
        if (is_same.any() and (~is_same).any()
                and rho[is_same].mean() - rho[~is_same].mean() >= observed):
            exceed += 1
    return {"same_mean": float(same.mean()), "cross_mean": float(cross.mean()),
            "contrast": observed,
            "perm_p": (exceed + 1) / (permutations + 1),
            "n_same": len(same), "n_cross": len(cross)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--permutations", type=int, default=N_PERM)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    panel = load_matrix(PANEL_PATH)
    seqs = mech.strain_sequences(panel)
    catnap = catnap_profiles(panel, seqs)
    dms_prof = dms_profiles()
    pairs = pair_table(catnap, dms_prof)
    summaries = {"rho": contrast(pairs, "rho", args.permutations, args.seed),
                 "shared": contrast(pairs, "shared", args.permutations, args.seed)}
    for summary in summaries.values():
        print(summary)
    for rho in pairs.loc[pairs["same"]].itertuples():
        print({"antibody": rho.catnap_ab, "n_positions": rho.n_positions,
               "rho": round(rho.rho, 4) if np.isfinite(rho.rho) else None})
    paths.ensure_dir(paths.OUT)
    out = os.path.join(paths.OUT, "dms_catnap_profile_validation.csv")
    with open(out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(pairs.columns))
        writer.writeheader()
        writer.writerows(pairs.round(4).to_dict("records"))
    print("wrote", out)


if __name__ == "__main__":
    main()
