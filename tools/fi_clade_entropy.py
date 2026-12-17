"""Is a bnAb's feature-importance top-N clade-diagnostic? (HYPOTHESES row 38)

For each bNAb-ReP alignment: per column, the residue entropy explained by the
header subtype (1 - H_within/H_total); then the percentile of each top-N
feature-importance column within its n_variants bucket. Under no clade
contamination the median percentile is 0.5.

Usage:
    python tools/fi_clade_entropy.py
Outputs:
    stdout only - one line per bnAb, then a sign test across bnAbs.
"""
from __future__ import annotations

import os
import sys
from collections import defaultdict

import numpy as np
from Bio import SeqIO

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import escape_validation as esv  # noqa: E402
from src.lib import paths  # noqa: E402

TOP_N = 20
SEED = 0


def column_explained(A: np.ndarray, subtypes: np.ndarray):
    """Per column: 1 - H_within/H_total and the number of distinct residues."""
    n, L = A.shape
    codes = np.unique(subtypes, return_inverse=True)[1]
    G = codes.max() + 1
    explained = np.full(L, np.nan)
    n_variants = np.zeros(L, dtype=int)
    for c in range(L):
        col = A[:, c]
        ok = col != "-"
        if ok.sum() < 2:
            continue
        _, rid = np.unique(col[ok], return_inverse=True)
        V = rid.max() + 1
        n_variants[c] = V
        joint = np.bincount(codes[ok] * V + rid, minlength=G * V).reshape(G, V)
        p_r = joint.sum(axis=0) / joint.sum()
        h_total = -np.sum(p_r * np.log(p_r))
        if h_total <= 0:
            continue
        rows = joint.sum(axis=1, keepdims=True)
        with np.errstate(divide="ignore", invalid="ignore"):
            h_within = np.nansum(
                joint.sum(axis=1) / joint.sum()
                * np.where(joint > 0, -joint / rows * np.log(joint / rows), 0.0).sum(axis=1))
        explained[c] = 1 - h_within / h_total
    return explained, n_variants


def percentiles(explained: np.ndarray, n_variants: np.ndarray) -> np.ndarray:
    """Percentile of each column within its n_variants bucket."""
    buckets = defaultdict(list)
    for c in np.where(np.isfinite(explained))[0]:
        buckets[n_variants[c]].append(c)
    pct = np.full(len(explained), np.nan)
    for cols in buckets.values():
        order = explained[cols].argsort().argsort()
        pct[cols] = (order + 0.5) / len(cols)
    return pct


def main() -> None:
    from scipy.stats import binomtest

    aln_dir = os.path.join(paths.DATA, "bNAb-ReP", "alignments")
    medians = {}
    for f in sorted(os.listdir(aln_dir)):
        if not f.endswith("_alignment.fasta"):
            continue
        bnab = f[:-len("_IC50_50_alignment.fasta")]
        records = list(SeqIO.parse(os.path.join(aln_dir, f), "fasta"))
        A = np.array([list(str(r.seq)) for r in records])
        subtypes = np.array([esv.subtype_of(r.id) for r in records])
        explained, nvar = column_explained(A, subtypes)

        fi = esv.load_feature_importance(bnab)
        cols = (fi.drop_duplicates("hxb2_pos").nlargest(TOP_N, "importance")["aln_idx"] - 1).to_numpy()
        cols = cols[(cols >= 0) & (cols < A.shape[1])]
        med = float(np.nanmedian(percentiles(explained, nvar)[cols]))
        medians[bnab] = med
        print(f"{bnab:12s} n={A.shape[0]:4d} L={A.shape[1]:4d} FI median percentile {med:.2f}")

    vals = np.array([v for v in medians.values() if np.isfinite(v)])
    above = int((vals > 0.5).sum())
    print(f"\n{above}/{len(vals)} above 0.5, sign test p {binomtest(above, len(vals), 0.5).pvalue:.2f}")


if __name__ == "__main__":
    main()
