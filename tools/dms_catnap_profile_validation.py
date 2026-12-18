#!/usr/bin/env python3
"""Track 3b - does the CATNAP positional profile agree with independent DMS escape?

Question: the class-specific positional overlap is measured on CATNAP
neutralisation. If the per-antibody positional profiles are real escape
positions, they must agree with an independent measurement of the same
antibody's escape - deep mutational scanning on BF520 and TRO.11 Env, which
never enters the CATNAP analysis.

Model: per antibody, the CATNAP profile is the per-HxB2-position adjusted
R^2 of resistance explained by Env allele (bnab_redundancy_mechanism); the
DMS profile is the per-HxB2-position escape (dms.escape_matrix for BF520,
dms.tro11_escape_matrix - single-mutant prob_escape - for TRO.11), averaged
over strains when an antibody was scanned more than once. Agreement is the
Spearman correlation over shared positions and the top-k positional overlap
with its exact hypergeometric null. The null pairing is cross-antibody.

Four modes are fixed before the run (the earlier unrestricted check was
negative, so this is its fair version):
  all                       both strains, every shared position
  tolerance                 positions above the median entry tolerance
  epitope                   positions inside the CATNAP antibody's coarse
                            HxB2 epitope region (src/lib/env.py)
  tro11_tolerance_epitope   TRO.11 single-mutant data only, tolerance and
                            epitope restricted - the strictest fair test

Usage:
    dms_catnap_profile_validation.py [--permutations 10000]

Outputs:
    outputs/dms_catnap_profile_validation.csv   one row per pair and mode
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
from src.lib import dms, env as envlib, paths, stats  # noqa: E402

PANEL_PATH = os.path.join(paths.DATA, "catnap", "panel_matrix.csv")
DMS_STRAINS = {"BF520": ("007", "cd4"), "TRO11": ("tro11",)}
MODES = ("all", "tolerance", "epitope", "tro11_tolerance_epitope")
TOL_FILE = os.path.join("data", "TZM-bl_entry_func_effects.csv")
MIN_POSITIONS = 30
K = 20
N_PERM = 10_000
SEED = 0


def dms_by_strain() -> dict[str, dict[str, pd.Series]]:
    """Strain -> antibody -> per-HxB2 escape profile."""
    out = {}
    for strain, repos in DMS_STRAINS.items():
        frames = []
        for repo in repos:
            path = os.path.join(paths.DATA, "dms", repo)
            if not os.path.exists(path):
                continue
            frames.append(dms.escape_matrix(path) if repo != "tro11"
                          else dms.tro11_escape_matrix(path))
        if not frames:
            continue
        profiles = {}
        for ab in sorted(set().union(*[f.columns for f in frames])):
            profiles[ab] = pd.concat([f[ab] for f in frames if ab in f.columns],
                                     axis=1).mean(axis=1, skipna=True)
        out[strain] = profiles
    return out


def tolerance_by_strain() -> dict[str, pd.Series]:
    """Strain -> per-HxB2 median entry effect (from the first repo that has it)."""
    out = {}
    for strain, repos in DMS_STRAINS.items():
        for repo in repos:
            path = os.path.join(paths.DATA, "dms", repo)
            if os.path.exists(os.path.join(path, TOL_FILE)):
                out[strain] = dms.mutation_tolerance(path)["median_effect"]
                break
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


def region_positions(positions, regions: tuple[str, ...]) -> list[int]:
    """Positions inside any of the named HxB2 regions."""
    spans = [envlib.EPITOPE_REGIONS[name] for name in regions
             if name in envlib.EPITOPE_REGIONS]
    return [p for p in positions
            if any(lo <= p <= hi for lo, hi in spans)]


def tolerance_positions(positions, tolerance: pd.Series | None) -> list[int]:
    """Positions above the median tolerance over the given positions."""
    if tolerance is None or not positions:
        return list(positions)
    values = tolerance.reindex(positions)
    return [p for p, v in zip(positions, values) if np.isfinite(v) and v > values.median()]


def pair_table(catnap: dict[str, pd.Series], dms_prof: dict[str, pd.Series],
               classes: dict[str, str], tolerance: pd.Series | None,
               mode: str, k: int = K) -> pd.DataFrame:
    """Every CATNAP profile against every DMS profile under one fixed mode."""
    tol_match = "tolerance" in mode
    epitope = "epitope" in mode
    rows = []
    for ab_c, prof_c in catnap.items():
        regions = mech.CLASS_REGIONS.get(classes.get(ab_c, ""), ())
        if epitope and not regions:
            continue
        for ab_d, prof_d in dms_prof.items():
            common = sorted(prof_c.index.intersection(prof_d.index))
            if tol_match:
                common = tolerance_positions(common, tolerance)
            if epitope:
                common = region_positions(common, regions)
            row = {"mode": mode, "catnap_ab": ab_c, "dms_ab": ab_d,
                   "same": ab_c == ab_d, "n_positions": len(common),
                   "rho": np.nan, "shared": np.nan, "jaccard": np.nan, "p": np.nan}
            if len(common) >= MIN_POSITIONS:
                row["rho"] = profile_rho(prof_c.reindex(common),
                                         prof_d.reindex(common))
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
    values = pairs[value].to_numpy()
    names = sorted(set(dms_names))
    exceed = 0
    for _ in range(permutations):
        shuffled = dict(zip(names, rng.permutation(names)))
        is_same = np.array([catnap_names[i] == shuffled[dms_names[i]]
                            for i in range(len(values))])
        if (is_same.any() and (~is_same).any()
                and values[is_same].mean() - values[~is_same].mean() >= observed):
            exceed += 1
    return {"same_mean": float(same.mean()), "cross_mean": float(cross.mean()),
            "contrast": observed, "perm_p": (exceed + 1) / (permutations + 1),
            "n_same": len(same), "n_cross": len(cross)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--permutations", type=int, default=N_PERM)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    panel = load_matrix(PANEL_PATH)
    catnap = catnap_profiles(panel, mech.strain_sequences(panel))
    classes = {ab: mech.brp.coarse_class(panel.classes[i])
               for i, ab in enumerate(panel.bnabs)}
    by_strain = dms_by_strain()
    tolerance = tolerance_by_strain()
    tables = []
    for mode in MODES:
        strains = ("TRO11",) if mode.startswith("tro11") else tuple(DMS_STRAINS)
        available = [s for s in strains if s in by_strain]
        if not available:
            continue
        names = sorted(set().union(*[by_strain[s].keys() for s in available]))
        dms_prof = {ab: pd.concat([by_strain[s][ab] for s in available
                                  if ab in by_strain[s]], axis=1).mean(axis=1, skipna=True)
                    for ab in names}
        tol = (pd.concat([tolerance[s] for s in available if s in tolerance], axis=1)
               .mean(axis=1, skipna=True) if any(s in tolerance for s in available)
               else None)
        table = pair_table(catnap, dms_prof, classes, tol, mode)
        tables.append(table)
        print({"mode": mode, "strains": available,
               "rho": contrast(table, "rho", args.permutations, args.seed),
               "shared": contrast(table, "shared", args.permutations, args.seed)})
    pairs = pd.concat(tables, ignore_index=True)
    paths.ensure_dir(paths.OUT)
    out = os.path.join(paths.OUT, "dms_catnap_profile_validation.csv")
    with open(out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(pairs.columns))
        writer.writeheader()
        writer.writerows(pairs.round(4).to_dict("records"))
    print("wrote", out)


if __name__ == "__main__":
    main()
