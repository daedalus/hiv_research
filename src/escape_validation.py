"""Track 1d - Validate the vulnerability map against FUNCTIONAL epitope data.

All crystal contacts were the wrong ground truth (Track 1c was negative).
Here the positive set is functional: positions where sequence variation is
statistically associated with loss of neutralization.

Two sources, from the bNAb-ReP repository (RedaRawi et al., github.com/RedaRawi/bNAb-ReP):
  1. EXPERIMENTAL (strong): for the two bnAbs with published IC50 labels
     (VRC01, VRC34.01), we parse the aligned Env sequences + binary
     neutralisation labels, run a per-column Fisher exact test of
     residue-vs-resistance, correct with Benjamini-Hochberg, and call
     significant columns escape positions. The strains are not independent:
     headers carry the HIV-1 subtype, so the same columns are also tested with
     a Cochran-Mantel-Haenszel statistic stratified by subtype, which removes
     columns whose association is only clade discrimination. Columns are
     mapped to HxB2 through the repository's alignment->HXB2 table.
  2. MODEL-DERIVED (secondary, all 33 bnAbs): the repository's per-bnAb feature
     importance table gives HxB2 positions ranked by their contribution to a
     trained resistance classifier. Top-N positions are treated as functional
     sites. This is a proxy, not raw data, and is labelled as such.

For each positive set we ask: does our conserved+exposed score rank these
positions above the rest? (AUC on the fair universe of positions with both
exposure and conservation.)

Usage:
    python -m src.main escape_validation --top-n 20
Outputs:
    outputs/escape_validation.csv, outputs/escape_report.md,
    outputs/escape_auc_distribution.png
"""
from __future__ import annotations

import os
import re
from collections import Counter

import numpy as np
import pandas as pd

from .lib import env, io, paths, plotting, stats

REPO_URL = "https://github.com/RedaRawi/bNAb-ReP"
REPO_DIR = os.path.join(paths.DATA, "bNAb-ReP")

EXPERIMENTAL = ["VRC01", "VRC34.01"]

ALPHA = 0.01        # BH family-wise level for a column to count as escape
MIN_VARIANT = 8     # a residue must occur at least this often (and this rarely)
MIN_MARGIN = 3     # minimum margin in the pooled 2x2 table
MIN_EFFECT = 0.25  # |risk difference| for a pooled column to count as escape


def ensure_repo() -> str:
    return io.ensure_git_repo(REPO_URL, REPO_DIR)


def subtype_of(header: str) -> str:
    """HIV-1 subtype from the bNAb-ReP/LANL header: 'C.IN...' -> 'C'."""
    return header.split(".")[0]


def parse_hxb2(no: str) -> int | None:
    m = re.match(r"(\d+)", str(no))
    return int(m.group(1)) if m else None


def load_feature_importance(bnab: str) -> pd.DataFrame:
    path = os.path.join(REPO_DIR, "feature_importance", f"{bnab}_finalFeatureImportance.csv")
    df = pd.read_csv(path)
    df["hxb2_pos"] = df["HXB2no"].map(parse_hxb2)
    df["aln_idx"] = df["aln"].astype(str).str.split("_").str[0].astype(int)
    return df.dropna(subset=["hxb2_pos"])


def experimental_escape(bnab: str, alpha: float = ALPHA) -> dict[str, tuple[set[int], int]]:
    """Escape positions (HxB2) per method from the labelled alignment.

    Returns {"pooled_fisher": (positions, n_columns), "cmh_subtype": (...)}.
    Pooled Fisher treats strains as independent; CMH conditions each column
    on subtype and keeps only associations that survive within clades.
    """
    from Bio import SeqIO
    from scipy.stats import fisher_exact

    aln_path = os.path.join(REPO_DIR, "training", "example",
                            f"{bnab}_IC50_50_alignment.fasta")
    lab_path = os.path.join(REPO_DIR, "training", "example",
                            f"{bnab}_IC50_50_neutralization.txt")
    records = list(SeqIO.parse(aln_path, "fasta"))
    subtypes = np.array([subtype_of(r.id) for r in records])
    A = np.array([list(str(r.seq)) for r in records])  # (n, L)
    labels = np.array([int(x) for x in open(lab_path).read().split()])
    assert len(A) == len(labels), (len(A), len(labels))
    n, L = A.shape

    res = labels.astype(bool)
    codes = np.unique(subtypes, return_inverse=True)[1]
    groups = int(codes.max()) + 1
    p_pool = np.ones(L)
    p_cmh = np.ones(L)
    effect = np.zeros(L)

    for c in range(L):
        col = A[:, c]
        vals, counts = np.unique(col, return_counts=True)
        for v, cnt in zip(vals, counts):
            if v == "-" or cnt < MIN_VARIANT or cnt > n - MIN_VARIANT:
                continue
            present = col == v
            k = int(present.sum())
            a = int((present & res).sum())
            b, cc = k - a, int(res.sum()) - a
            d = n - k - cc
            if min(k, n - k) < MIN_MARGIN:
                continue
            # pooled Fisher: treats every strain as an independent sample
            p = fisher_exact([[a, b], [cc, d]])[1]
            if p < p_pool[c]:
                p_pool[c] = p
                effect[c] = abs(a / k - cc / (n - k))
            # CMH within subtype: a clade-discriminating column loses its
            # association once each subtype is compared with itself
            ak = np.bincount(codes[present & res], minlength=groups)
            bk = np.bincount(codes[present & ~res], minlength=groups)
            ck = np.bincount(codes[~present & res], minlength=groups)
            dk = np.bincount(codes[~present & ~res], minlength=groups)
            p_cmh[c] = min(p_cmh[c], stats.cmh_test(ak, bk, ck, dk)[1])

    q_pool = stats.bh_qvalues(p_pool)
    q_cmh = stats.bh_qvalues(p_cmh)
    significant = {
        "pooled_fisher": (q_pool < alpha) & (effect >= MIN_EFFECT),
        "cmh_subtype": q_cmh < alpha,
    }

    fi = load_feature_importance(bnab)
    col2hxb2 = dict(zip(fi["aln_idx"] - 1, fi["hxb2_pos"].astype(int)))
    out = {}
    for method, cols in significant.items():
        idx = np.where(cols)[0]
        out[method] = ({col2hxb2[c] for c in idx if c in col2hxb2}, len(idx))
    return out


def evaluate(uni: pd.DataFrame, positives: set[int], signal: str) -> float:
    labels = uni["hxb2_pos"].isin(positives).to_numpy().astype(int)
    return stats.rank_auc(uni[signal].to_numpy(), labels)


def _experimental_rows(uni: pd.DataFrame, signals: list[str]) -> tuple[list[dict], dict]:
    """AUC rows for both escape-calling methods on the two labelled bnAbs.

    Returns the rows plus the positive sets keyed by (bnab, method).
    """
    rows, pos_sets = [], {}
    print("\nExperimental escape (pooled Fisher vs CMH within subtype):")
    for bnab in EXPERIMENTAL:
        for method, (pos, n_sig) in experimental_escape(bnab).items():
            pos_sets[(bnab, method)] = pos
            aucs = {s: evaluate(uni, pos, s) for s in signals}
            rows.append({"source": "experimental", "bnab": bnab, "method": method,
                         "n_pos": len(pos), "n_sig_cols": n_sig,
                         **{f"auc_{s}": aucs[s] for s in signals}})
            print(f"  {bnab:8s} {method:13s} {len(pos):3d} HxB2 positions ({n_sig} sig columns) "
                  f"| AUC score={aucs['score']:.3f} robust={aucs['cluster_robustness']:.3f} "
                  f"sasa={aucs['rel_sasa']:.3f} ident={aucs['frac_identical']:.3f}")
    return rows, pos_sets


def run(top_n: int = 20) -> None:
    paths.ensure_dir(paths.OUT)
    ensure_repo()

    uni = env.load_fair_universe()
    print(f"Fair universe: {len(uni)} HxB2 positions")

    signals = ["frac_identical", "cluster_robustness", "rel_sasa", "score"]
    rows = []

    # ---- 1. experimental escape (2 bnAbs) ----
    rows, pos_sets = _experimental_rows(uni, signals)

    # ---- 2. feature-importance proxy (33 bnAbs) ----
    print(f"\nFeature-importance proxy (top {top_n} positions per bnAb):")
    fi_files = sorted(f[:-len("_finalFeatureImportance.csv")]
                      for f in os.listdir(os.path.join(REPO_DIR, "feature_importance"))
                      if f.endswith("_finalFeatureImportance.csv"))
    proxy_aucs = {s: [] for s in signals}
    for bnab in fi_files:
        fi = load_feature_importance(bnab)
        top = (fi.drop_duplicates("hxb2_pos")
                 .nlargest(top_n, "importance")["hxb2_pos"].astype(int))
        pos = set(top)
        aucs = {s: evaluate(uni, pos, s) for s in signals}
        for s in signals:
            proxy_aucs[s].append(aucs[s])
        rows.append({"source": "feature_importance_proxy", "bnab": bnab,
                     "method": "top_n_proxy",
                     "n_pos": len(pos), "n_sig_cols": len(fi),
                     **{f"auc_{s}": aucs[s] for s in signals}})
    for s in signals:
        arr = np.array(proxy_aucs[s])
        print(f"  {s:18s} mean AUC={np.nanmean(arr):.3f} median={np.nanmedian(arr):.3f} "
              f"sd={np.nanstd(arr):.3f} (n={len(arr)})")

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(paths.OUT, "escape_validation.csv"), index=False)

    # ---- report ----
    lines = ["# Functional-epitope validation of the vulnerability map", "",
             f"Fair universe: {len(uni)} HxB2 positions with exposure + conservation.", "",
             "## Experimental escape positions (two labelled bnAbs)", ""]
    for r in rows:
        if r["source"] == "experimental":
            lines.append(f"### {r['bnab']} - {r['method']} ({r['n_pos']} positions, "
                         f"{r['n_sig_cols']} significant alignment columns)")
            for s in signals:
                lines.append(f"- AUC {s}: {r['auc_'+s]:.3f}")
            regions = Counter(env.region_of(int(p))
                              for p in pos_sets[(r["bnab"], r["method"])])
            lines.append("- top regions: "
                         + ", ".join(f"{k} {v}" for k, v in regions.most_common(5)))
            lines.append("")
    lines += ["## Feature-importance proxy (33 bnAbs, top-N functional sites)", ""]
    for s in signals:
        arr = np.array(proxy_aucs[s])
        lines.append(f"- {s}: mean AUC {np.nanmean(arr):.3f} "
                     f"(median {np.nanmedian(arr):.3f}, sd {np.nanstd(arr):.3f})")
    lines += ["", "AUC 0.5 = no better than chance. The proxy is model-derived, "
              "not raw experimental data.", ""]
    with open(os.path.join(paths.OUT, "escape_report.md"), "w") as fh:
        fh.write("\n".join(lines))

    # ---- plot ----
    plt = plotting.pyplot()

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
    fig.savefig(os.path.join(paths.OUT, "escape_auc_distribution.png"), dpi=140)
    plt.close(fig)
    print("\nWrote outputs/escape_validation.csv, escape_report.md, escape_auc_distribution.png")
