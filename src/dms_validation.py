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
    python -m src.dms_validation
Outputs:
    outputs/dms_validation.csv, outputs/dms_report.md, outputs/dms_validation.png
"""
from __future__ import annotations

import glob
import os
import subprocess

import numpy as np
import pandas as pd

from . import validate_epitopes as ve

DATA = os.path.join(os.path.dirname(__file__), "..", "data")
OUT = os.path.join(os.path.dirname(__file__), "..", "outputs")
DMS_DIR = os.path.join(DATA, "dms")

REPOS = {
    "007": "https://github.com/dms-vep/HIV_Envelope_BF520_DMS_007",
    "cd4": "https://github.com/dms-vep/HIV_Envelope_BF520_DMS_CD4bs_sera",
}


def ensure_repos() -> dict[str, str]:
    paths = {}
    for key, url in REPOS.items():
        path = os.path.join(DMS_DIR, key)
        if not os.path.isdir(os.path.join(path, ".git")):
            os.makedirs(DMS_DIR, exist_ok=True)
            subprocess.run(["git", "clone", "--depth", "1", "-q", url, path], check=True)
        paths[key] = path
    return paths


def numbering(path: str, col: str) -> pd.DataFrame:
    df = pd.read_csv(path)
    # reference_site can contain insertion codes like "4a"; keep the HxB2 integer
    df["hxb2_pos"] = (df["reference_site"].astype(str).str.extract(r"^(\d+)")[0]
                      .astype(float))
    df = df.dropna(subset=["hxb2_pos"])
    return df[["sequential_site", "hxb2_pos", "region"]].astype({"hxb2_pos": int})


def mutation_tolerance(path: str) -> pd.DataFrame:
    """Per HxB2 position: median functional effect and fraction deleterious."""
    num = numbering(os.path.join(path, "data", "site_numbering_map.csv"), "reference_site")
    eff = pd.read_csv(os.path.join(path, "data", "TZM-bl_entry_func_effects.csv"))
    eff["site"] = pd.to_numeric(eff["site"], errors="coerce")
    eff = eff.dropna(subset=["site"]).astype({"site": int})
    eff = eff.merge(num, left_on="site", right_on="sequential_site")
    g = eff.groupby("hxb2_pos")["effect"]
    out = pd.DataFrame({
        "median_effect": g.median(),
        "frac_deleterious": g.apply(lambda x: float((x <= -0.5).mean())),
        "n_mutants": g.size(),
    })
    return out


def escape_matrix(path: str) -> pd.DataFrame:
    """(HxB2 position x antibody) matrix of max escape over mutations."""
    num = numbering(os.path.join(path, "results", "site_numbering", "site_numbering_map.csv"),
                    "reference_site")
    files = sorted(glob.glob(os.path.join(path, "results", "antibody_escape", "*_avg.csv")))
    cols = {}
    for f in files:
        ab = os.path.basename(f)[: -len("_avg.csv")]
        e = pd.read_csv(f)[["site", "escape_mean"]]
        e["site"] = pd.to_numeric(e["site"], errors="coerce")
        e = e.dropna(subset=["site"]).astype({"site": int})
        e = e.merge(num, left_on="site", right_on="sequential_site")
        per_pos = e.groupby("hxb2_pos")["escape_mean"].max()
        cols[ab] = per_pos
    return pd.DataFrame(cols)


def main() -> None:
    os.makedirs(OUT, exist_ok=True)
    paths = ensure_repos()

    vuln = pd.read_csv(os.path.join(OUT, "env_vulnerability.csv"))
    vuln["hxb2_pos"] = vuln["hxb2_pos"].astype(int)
    uni = vuln.dropna(subset=["rel_sasa", "cluster_robustness"]).set_index("hxb2_pos")

    tol = mutation_tolerance(paths["007"])
    esc = escape_matrix(paths["cd4"])
    print(f"mutation tolerance: {len(tol)} HxB2 positions; "
          f"escape matrix: {esc.shape[0]} positions x {esc.shape[1]} antibodies")

    # join onto the fair universe
    U = uni.join(tol, how="left").join(
        pd.DataFrame({"escape_max": esc.max(axis=1), "escape_mean": esc.mean(axis=1)}),
        how="left")
    N = len(U)

    def labels_quartile(series: pd.Series, high: bool) -> pd.Series:
        s = series.dropna()
        q = s.quantile(0.75 if high else 0.25)
        lab = pd.Series(np.nan, index=U.index)
        if high:
            lab[series.index] = (series >= q).astype(float)
        else:
            lab[series.index] = (series <= q).astype(float)
        return lab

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
            res[f"auc_{s}"] = ve.auc(U.loc[mask, s].to_numpy(), y)
        rows.append(res)
        print(f"  {name:42s} n={int(y.sum())}/{int(mask.sum())} "
              f"| score={res['auc_score']:.3f} robust={res['auc_cluster_robustness']:.3f} "
              f"sasa={res['auc_rel_sasa']:.3f} ident={res['auc_frac_identical']:.3f}")

    # per-antibody escape AUC
    per_ab = []
    for ab in esc.columns:
        s = U.index.map(esc[ab])
        lab = pd.Series(s, index=U.index)
        q = lab.dropna().quantile(0.75)
        mask = lab.notna()
        y = (lab[mask] >= q).to_numpy().astype(int)
        if y.sum() == 0:
            continue
        per_ab.append({"antibody": ab, "n_pos": int(y.sum()),
                       "auc_score": ve.auc(U.loc[mask, "score"].to_numpy(), y),
                       "auc_robustness": ve.auc(U.loc[mask, "cluster_robustness"].to_numpy(), y),
                       "auc_sasa": ve.auc(U.loc[mask, "rel_sasa"].to_numpy(), y)})
    padf = pd.DataFrame(per_ab)
    print("\nPer-antibody escape AUC (top quartile positions):")
    print(padf.to_string(index=False, float_format=lambda x: f"{x:.3f}"))

    pd.DataFrame(rows).to_csv(os.path.join(OUT, "dms_validation.csv"), index=False)
    padf.to_csv(os.path.join(OUT, "dms_per_antibody.csv"), index=False)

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
    with open(os.path.join(OUT, "dms_report.md"), "w") as fh:
        fh.write("\n".join(lines))

    # plot
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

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
    fig.savefig(os.path.join(OUT, "dms_validation.png"), dpi=140)
    plt.close(fig)
    print("\nWrote outputs/dms_validation.csv, dms_per_antibody.csv, dms_report.md, dms_validation.png")


if __name__ == "__main__":
    main()
