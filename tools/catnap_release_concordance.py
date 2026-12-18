#!/usr/bin/env python3
"""Cross-release concordance of the CATNAP panels.

Quantifies how much the 2020 and 2025 CATNAP releases disagree on the
bnAb-strain pairs they share, and whether the disagreement changes the
Track 3 cocktail's per-strain calls. This bounds the measurement noise
behind every Track 3 claim (the releases are cumulative, so shared pairs
should agree almost exactly).

Usage:
    python tools/catnap_release_concordance.py
Outputs:
    outputs/catnap_release_concordance.csv
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src.bnab_coverage import THRESHOLD, load_matrix  # noqa: E402
from src.lib import paths, stats  # noqa: E402

OLD = os.path.join(paths.DATA, "catnap", "2020", "panel_matrix.csv")
NEW = os.path.join(paths.DATA, "catnap", "panel_matrix.csv")
COCKTAILS = (("10E8", "VRC07"), ("10E8", "VRC01", "PGDM1400"))


def shared_pairs(p_old, p_new):
    """Measured-in-both (bnAb, strain) IC50 pairs on the shared names."""
    new_ab = {b: i for i, b in enumerate(p_new.bnabs)}
    new_st = {s: i for i, s in enumerate(p_new.strains)}
    rows = [(old_i, old_j, new_ab[b], new_st[s])
            for old_i, b in enumerate(p_old.bnabs) if b in new_ab
            for old_j, s in enumerate(p_old.strains) if s in new_st]
    a = np.array([p_old.ic50[i, j] for i, j, _, _ in rows])
    b = np.array([p_new.ic50[x, y] for _, _, x, y in rows])
    ok = np.isfinite(a) & np.isfinite(b)
    return a[ok], b[ok]


def concordance(p_old, p_new, thresh=THRESHOLD):
    """Flat agreement statistics between two releases."""
    a, b = shared_pairs(p_old, p_new)
    out = {"shared_pairs": len(a),
           "identical_frac": round(float(np.mean(np.abs(b / a - 1) < 1e-6)), 4),
           "spearman": round(stats.spearman(np.log10(a), np.log10(b)), 4)}
    for t in (1.0, 10.0, 100.0):
        out[f"flip_frac_{t:g}"] = round(float(np.mean((a < t) != (b < t))), 5)
    return out


def cocktail_call_diff(p_old, p_new, combo, thresh=THRESHOLD):
    """Number of shared strains whose covered call differs between releases."""
    ab = {b: i for i, b in enumerate(p_new.bnabs)}
    if any(n not in ab for n in combo):
        return ""
    strains = [s for s in p_old.strains if s in set(p_new.strains)]
    old_idx = [p_old.strains.index(s) for s in strains]
    new_idx = [p_new.strains.index(s) for s in strains]

    def covered(p, idx):
        ic = np.array([p.ic50[p.bnabs.index(n)][idx] for n in combo])
        return np.where(np.isfinite(ic), ic, np.inf).min(axis=0) < thresh

    return int((covered(p_old, old_idx) != covered(p_new, new_idx)).sum())


def main():
    paths.ensure_dir(paths.OUT)
    p_old, p_new = load_matrix(OLD), load_matrix(NEW)
    row = concordance(p_old, p_new)
    for i, combo in enumerate(COCKTAILS, 2):
        row[f"cocktail{i}_strain_calls_differ"] = cocktail_call_diff(p_old, p_new, combo)
    pd.DataFrame([row]).to_csv(
        os.path.join(paths.OUT, "catnap_release_concordance.csv"), index=False)
    print(row)


if __name__ == "__main__":
    main()
