"""Track 1e - Deep-mutational-scanning validation: is the shortlist escape-constrained?

Track 1d showed conserved+exposed positions are anti-correlated with functional
escape. Two explanations compete:
  (a) conserved sites are not functional epitopes (heuristic is wrong), or
  (b) conserved sites are escape-constrained - mutations there are costly, so
      the virus cannot escape - which would make them attractive targets.

DMS separates these. We use two BF520 Env datasets (all in HxB2 numbering):
  - mutation tolerance: per-mutation functional effects on viral entry
    (dms-vep/HIV_Envelope_BF520_DMS_007). Intolerant positions have very
    negative median effect.
  - antibody escape: averaged escape scores for 7 antibodies
    (dms-vep/HIV_Envelope_BF520_DMS_CD4bs_sera).

Tests (AUC of our vulnerability score, chance = 0.5):
  - intolerant positions (bottom quartile of median effect): AUC > 0.5 supports (b)
  - escape-hot positions (top quartile of escape):    AUC > 0.5 supports targeting

Usage:
    python -m src.main dms_validation
Outputs:
    outputs/dms_validation.csv, outputs/dms_report.md, outputs/dms_validation.png
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

from .lib import dms, env, paths, plotting, stats


def labels_quartile(series: pd.Series, high: bool) -> pd.Series:
    """Top (high) or bottom quartile labels; NaN where the value is missing.

    The threshold is the pandas quantile of the present values and the
    comparison is inclusive (>= high, <= low), so ties at it all count.
    Missing values stay NaN: a position without a measurement is not a
    negative example.
    """
    present = series.dropna()
    lab = pd.Series(np.nan, index=series.index)
    if present.empty:
        return lab
    q = present.quantile(0.75 if high else 0.25)
    lab[present.index] = (present >= q if high else present <= q).astype(float)
    return lab


def run() -> None:
    paths.ensure_dir(paths.OUT)
    repo_paths = dms.ensure_repos()

    uni = env.load_fair_universe().set_index("hxb2_pos")

    tol = dms.mutation_tolerance(repo_paths["007"])
    esc = dms.escape_matrix(repo_paths["cd4"])
    print(f"mutation tolerance: {len(tol)} HxB2 positions; "
          f"escape matrix: {esc.shape[0]} positions x {esc.shape[1]} antibodies")

    # join onto the fair universe
    U = uni.join(tol, how="left").join(
        pd.DataFrame({"escape_max": esc.max(axis=1), "escape_mean": esc.mean(axis=1)}),
        how="left")
    N = len(U)

    signals = ["frac_identical", "cluster_robustness", "rel_sasa", "score"]
    tests = {
        "intolerant (supports escape-constraint)": labels_quartile(U["median_effect"], high=False),
        "escape-hot (supports targeting)": labels_quartile(U["escape_max"], high=True),
    }

    rows = []
    print("\nAUC by test (chance 0.5):")
    for name, lab in tests.items():
        mask = lab.notna()
        y = lab[mask].to_numpy().astype(int)
        res = {"test": name, "n_pos": int(y.sum()), "n_total": int(mask.sum())}
        for s in signals:
            res[f"auc_{s}"] = stats.rank_auc(U.loc[mask, s].to_numpy(), y)
        rows.append(res)
        print(f"  {name:42s} n={int(y.sum())}/{int(mask.sum())} "
              f"| score={res['auc_score']:.3f} robust={res['auc_cluster_robustness']:.3f} "
              f"sasa={res['auc_rel_sasa']:.3f} ident={res['auc_frac_identical']:.3f}")

    # per-antibody escape AUC
    per_ab = []
    for ab in esc.columns:
        s = U.index.map(esc[ab])
        lab = labels_quartile(pd.Series(s, index=U.index), high=True)
        mask = lab.notna()
        y = lab[mask].to_numpy().astype(int)
        if y.sum() == 0:
            continue
        per_ab.append({"antibody": ab, "n_pos": int(y.sum()),
                       "auc_score": stats.rank_auc(U.loc[mask, "score"].to_numpy(), y),
                       "auc_robustness": stats.rank_auc(U.loc[mask, "cluster_robustness"].to_numpy(), y),
                       "auc_sasa": stats.rank_auc(U.loc[mask, "rel_sasa"].to_numpy(), y)})
    padf = pd.DataFrame(per_ab)
    print("\nPer-antibody escape AUC (top quartile positions):")
    print(padf.to_string(index=False, float_format=lambda x: f"{x:.3f}"))

    pd.DataFrame(rows).to_csv(os.path.join(paths.OUT, "dms_validation.csv"), index=False)
    padf.to_csv(os.path.join(paths.OUT, "dms_per_antibody.csv"), index=False)

    # report
    lines = ["# DMS validation: is the shortlist escape-constrained?", "",
             f"Fair universe: {N} HxB2 positions with exposure + conservation.", "",
             "## Aggregate tests (AUC, chance = 0.5)", ""]
    for r in rows:
        lines.append(f"### {r['test']} ({r['n_pos']}/{r['n_total']} positive)")
        for s in signals:
            lines.append(f"- AUC {s}: {r['auc_'+s]:.3f}")
        lines.append("")
    lines += ["## Per-antibody escape AUC", "", padf.to_markdown(index=False), "",
              "Interpretation: intolerance AUC > 0.5 favours escape-constraint (b); "
              "escape-hot AUC > 0.5 favours the shortlist as target-proximal.", ""]
    with open(os.path.join(paths.OUT, "dms_report.md"), "w") as fh:
        fh.write("\n".join(lines))

    # plot
    plt = plotting.pyplot()

    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
    xs = np.arange(len(rows))
    for k, s in enumerate(signals):
        vals = [r[f"auc_{s}"] for r in rows]
        axes[0].bar(xs + (k - 1.5) * 0.18, vals, width=0.18, label=s)
    axes[0].axhline(0.5, ls="--", c="k", lw=0.7)
    axes[0].set_xticks(xs)
    axes[0].set_xticklabels([r["test"].split(" (")[0] for r in rows], fontsize=8)
    axes[0].set_ylabel("AUC")
    axes[0].set_title("Shortlist signal vs DMS labels")
    axes[0].legend(fontsize=7)

    sub = U.dropna(subset=["median_effect"])
    sc = axes[1].scatter(sub["cluster_robustness"], sub["median_effect"],
                        c=sub["rel_sasa"], cmap="magma", s=12)
    axes[1].set_xlabel("cross-cluster robustness")
    axes[1].set_ylabel("median functional effect (more negative = intolerant)")
    axes[1].set_title("Conservation vs mutation tolerance")
    fig.colorbar(sc, ax=axes[1], label="relative SASA")
    fig.tight_layout()
    fig.savefig(os.path.join(paths.OUT, "dms_validation.png"), dpi=140)
    plt.close(fig)
    print("\nWrote outputs/dms_validation.csv, dms_per_antibody.csv, dms_report.md, dms_validation.png")
