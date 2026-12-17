"""Track 1d - Validate the vulnerability map against FUNCTIONAL epitope data.

All crystal contacts were the wrong ground truth (Track 1c was negative).
Here the positive set is functional: positions where sequence variation is
statistically associated with loss of neutralization.

Two sources, from the bNAb-ReP repository (RedaRawi et al., github.com/RedaRawi/bNAb-ReP):
  1. EXPERIMENTAL (strong): for the two bnAbs with published IC50 labels
     (VRC01, VRC34.01), we parse the aligned Env sequences + binary
     neutralisation labels, run a per-column Fisher exact test of
     residue-vs-resistance, correct with Benjamini-Hochberg, and call
     significant columns escape positions. Columns are mapped to HxB2 through
     the repository's alignment->HXB2 table.
  2. MODEL-DERIVED (secondary, all 33 bnAbs): the repository's per-bnAb feature
     importance table gives HxB2 positions ranked by their contribution to a
     trained resistance classifier. Top-N positions are treated as functional
     sites. This is a proxy, not raw data, and is labelled as such.

For each positive set we ask: does our conserved+exposed score rank these
positions above the rest? (AUC on the fair universe of positions with both
exposure and conservation.)

Usage:
    python -m src.escape_validation --top-n 20
Outputs:
    outputs/escape_validation.csv, outputs/escape_report.md,
    outputs/escape_auc_distribution.png
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import subprocess

import numpy as np
import pandas as pd

from . import validate_epitopes as ve

DATA = os.path.join(os.path.dirname(__file__), "..", "data")
OUT = os.path.join(os.path.dirname(__file__), "..", "outputs")
REPO_URL = "https://github.com/RedaRawi/bNAb-ReP"
REPO_DIR = os.path.join(DATA, "bNAb-ReP")

EXPERIMENTAL = ["VRC01", "VRC34.01"]


def ensure_repo() -> str:
    if not os.path.isdir(os.path.join(REPO_DIR, "feature_importance")):
        subprocess.run(["git", "clone", "--depth", "1", "-q", REPO_URL, REPO_DIR],
                       check=True)
    return REPO_DIR


def parse_hxb2(no: str) -> int | None:
    m = re.match(r"(\d+)", str(no))
    return int(m.group(1)) if m else None


def load_feature_importance(bnab: str) -> pd.DataFrame:
    path = os.path.join(REPO_DIR, "feature_importance", f"{bnab}_finalFeatureImportance.csv")
    df = pd.read_csv(path)
    df["hxb2_pos"] = df["HXB2no"].map(parse_hxb2)
    df["aln_idx"] = df["aln"].astype(str).str.split("_").str[0].astype(int)
    return df.dropna(subset=["hxb2_pos"])


def bh_qvalues(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg q-values."""
    m = len(p)
    order = np.argsort(p)
    q = np.empty(m)
    prev = 1.0
    for rank in range(m, 0, -1):
        idx = order[rank - 1]
        val = min(prev, p[idx] * m / rank)
        q[idx] = val
        prev = val
    return q


def experimental_escape(bnab: str, alpha: float = 0.01) -> tuple[set[int], int]:
    """Significant escape positions (HxB2) from labelled alignment + IC50 labels."""
    from Bio import SeqIO
    from scipy.stats import fisher_exact

    aln_path = os.path.join(REPO_DIR, "training", "example",
                            f"{bnab}_IC50_50_alignment.fasta")
    lab_path = os.path.join(REPO_DIR, "training", "example",
                            f"{bnab}_IC50_50_neutralization.txt")
    aln = [str(r.seq) for r in SeqIO.parse(aln_path, "fasta")]
    labels = np.array([int(x) for x in open(lab_path).read().split()])
    assert len(aln) == len(labels), (len(aln), len(labels))
    A = np.array([list(s) for s in aln])  # (n, L)
    n, L = A.shape

    col_p = np.ones(L)
    col_effect = np.zeros(L)
    for c in range(L):
        col = A[:, c]
        vals, counts = np.unique(col, return_counts=True)
        best = 1.0
        best_eff = 0.0
        for v, cnt in zip(vals, counts):
            if v == "-" or cnt < 8 or cnt > n - 8:
                continue
            present = col == v
            a = int(((labels == 1) & present).sum())
            b = int(((labels == 0) & present).sum())
            cc = int(((labels == 1) & ~present).sum())
            d = int(((labels == 0) & ~present).sum())
            if min(a + b, cc + d) < 3:
                continue
            risk_res = a / max(a + b, 1)
            risk_other = cc / max(cc + d, 1)
            eff = abs(risk_res - risk_other)
            _, p = fisher_exact([[a, b], [cc, d]])
            if p < best:
                best, best_eff = p, eff
        col_p[c] = best
        col_effect[c] = best_eff

    q = bh_qvalues(col_p)
    sig_cols = set(np.where((q < alpha) & (col_effect >= 0.25))[0])

    fi = load_feature_importance(bnab)
    col2hxb2 = dict(zip(fi["aln_idx"] - 1, fi["hxb2_pos"].astype(int)))
    positions = {col2hxb2[c] for c in sig_cols if c in col2hxb2}
    return positions, len(sig_cols)


def evaluate(uni: pd.DataFrame, positives: set[int], signal: str) -> float:
    labels = uni["hxb2_pos"].isin(positives).to_numpy().astype(int)
    return ve.auc(uni[signal].to_numpy(), labels)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--top-n", type=int, default=20)
    args = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    ensure_repo()

    vuln = pd.read_csv(os.path.join(OUT, "env_vulnerability.csv"))
    vuln["hxb2_pos"] = vuln["hxb2_pos"].astype(int)
    uni = vuln.dropna(subset=["rel_sasa", "cluster_robustness"]).copy()
    print(f"Fair universe: {len(uni)} HxB2 positions")

    signals = ["frac_identical", "cluster_robustness", "rel_sasa", "score"]
    rows = []

    # ---- 1. experimental escape (2 bnAbs) ----
    exp_results = {}
    print("\nExperimental escape (Fisher + BH):")
    for bnab in EXPERIMENTAL:
        pos, n_sig = experimental_escape(bnab)
        exp_results[bnab] = pos
        aucs = {s: evaluate(uni, pos, s) for s in signals}
        rows.append({"source": "experimental", "bnab": bnab, "n_pos": len(pos),
                     "n_sig_cols": n_sig, **{f"auc_{s}": aucs[s] for s in signals}})
        print(f"  {bnab:8s} {len(pos):3d} HxB2 escape positions ({n_sig} sig columns) "
              f"| AUC score={aucs['score']:.3f} robust={aucs['cluster_robustness']:.3f} "
              f"sasa={aucs['rel_sasa']:.3f} ident={aucs['frac_identical']:.3f}")

    # ---- 2. feature-importance proxy (33 bnAbs) ----
    print(f"\nFeature-importance proxy (top {args.top_n} positions per bnAb):")
    fi_files = sorted(f[:-len("_finalFeatureImportance.csv")]
                      for f in os.listdir(os.path.join(REPO_DIR, "feature_importance"))
                      if f.endswith("_finalFeatureImportance.csv"))
    proxy_aucs = {s: [] for s in signals}
    for bnab in fi_files:
        fi = load_feature_importance(bnab)
        top = (fi.drop_duplicates("hxb2_pos")
                 .nlargest(args.top_n, "importance")["hxb2_pos"].astype(int))
        pos = set(top)
        aucs = {s: evaluate(uni, pos, s) for s in signals}
        for s in signals:
            proxy_aucs[s].append(aucs[s])
        rows.append({"source": "feature_importance_proxy", "bnab": bnab,
                     "n_pos": len(pos), "n_sig_cols": len(fi),
                     **{f"auc_{s}": aucs[s] for s in signals}})
    for s in signals:
        arr = np.array(proxy_aucs[s])
        print(f"  {s:18s} mean AUC={np.nanmean(arr):.3f} median={np.nanmedian(arr):.3f} "
              f"sd={np.nanstd(arr):.3f} (n={len(arr)})")

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "escape_validation.csv"), index=False)

    # ---- report ----
    lines = ["# Functional-epitope validation of the vulnerability map", "",
             f"Fair universe: {len(uni)} HxB2 positions with exposure + conservation.", "",
             "## Experimental escape positions (two labelled bnAbs)", ""]
    for r in rows:
        if r["source"] == "experimental":
            lines.append(f"### {r['bnab']} ({r['n_pos']} positions, "
                         f"{r['n_sig_cols']} significant alignment columns)")
            for s in signals:
                lines.append(f"- AUC {s}: {r['auc_'+s]:.3f}")
            lines.append("")
    lines += ["## Feature-importance proxy (33 bnAbs, top-N functional sites)", ""]
    for s in signals:
        arr = np.array(proxy_aucs[s])
        lines.append(f"- {s}: mean AUC {np.nanmean(arr):.3f} "
                     f"(median {np.nanmedian(arr):.3f}, sd {np.nanstd(arr):.3f})")
    lines += ["", "AUC 0.5 = no better than chance. The proxy is model-derived, "
              "not raw experimental data.", ""]
    with open(os.path.join(OUT, "escape_report.md"), "w") as fh:
        fh.write("\n".join(lines))

    # ---- plot ----
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(8, 4.5))
    arr = np.array(proxy_aucs["score"])
    ax.hist(arr, bins=14, color="#1f4e79", alpha=0.8)
    ax.axvline(0.5, c="k", ls="--", lw=1, label="chance")
    ax.axvline(np.nanmean(arr), c="crimson", lw=1.5,
               label=f"mean {np.nanmean(arr):.3f}")
    ax.set_xlabel("AUC of vulnerability score for top-N functional sites")
    ax.set_ylabel("number of bnAbs")
    ax.set_title("Does conservation predict functional epitopes? (33 bnAbs)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "escape_auc_distribution.png"), dpi=140)
    plt.close(fig)
    print("\nWrote outputs/escape_validation.csv, escape_report.md, escape_auc_distribution.png")


if __name__ == "__main__":
    main()
