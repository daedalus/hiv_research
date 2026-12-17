"""Track 1f - Does any combination of conservation and exposure predict escape?

Track 1e showed the product conservation x exposure cancels: conservation
predicts mutation intolerance, exposure predicts tolerance. This module tests
whether a better-formed combination recovers the DMS escape signal, using
leave-one-antibody-out (LOAOCV) cross-validation so nothing is tuned on the
antibody it is scored on.

Methods compared (mean AUC across the 7 BF520 DMS antibodies, chance 0.5):
  - conservation      : cluster robustness alone
  - exposure          : relative SASA alone
  - product           : the original robustness * exposure score
  - stratified_rank   : percentile of robustness within exposure deciles
                        (label-free; the "compare like with like" fix)
  - exposure_residual : robustness minus its linear fit on exposure
  - logit_additive     : logistic regression on [robustness, exposure], LOAOCV
  - logit_interaction  : logistic regression with the interaction term, LOAOCV

Usage:
    python -m src.main stratified_model
Outputs:
    outputs/stratified_model.csv, outputs/stratified_report.md,
    outputs/stratified_model.png
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from .lib import dms, env, modeling, paths, plotting, stats, validation

N_STRATA = 10


# ------------------------------------------------------------------ helpers
def stratified_rank(robust: np.ndarray, exposure: np.ndarray, n_strata: int = N_STRATA) -> np.ndarray:
    """Percentile of robustness within each exposure stratum (label-free)."""
    codes = pd.qcut(pd.Series(exposure), n_strata, labels=False, duplicates="drop")
    strata = codes.fillna(-1).to_numpy().astype(int)  # -1 = unbinnable (e.g. constant exposure)
    out = np.full(len(robust), np.nan)
    for s in np.unique(strata):
        idx = np.where(strata == s)[0]
        if len(idx) < 2:
            out[idx] = 0.5
            continue
        out[idx] = (rankdata(robust[idx]) - 0.5) / len(idx)
    return out


def exposure_residual(robust: np.ndarray, exposure: np.ndarray) -> np.ndarray:
    """Robustness minus its least-squares fit on exposure (label-free)."""
    A = np.column_stack([np.ones_like(exposure), exposure])
    coef, *_ = np.linalg.lstsq(A, robust, rcond=None)
    return robust - A @ coef


def additive_rank_aucs(static: dict[str, np.ndarray], per_ab: dict[str, list[float]],
                       kept: list[tuple[np.ndarray, np.ndarray]]) -> list[float]:
    """AUC of the sign-oriented rank sum, signs learned on the other antibodies.

    Never fits a factor's direction on the antibody it scores. A factor with
    an undefined mean AUC elsewhere gets sign 0 and contributes nothing.
    """
    pct = {name: validation.rank_percentiles(s) for name, s in static.items()}
    auc_mat = np.array([per_ab[name] for name in static]).T  # antibodies x factors
    out = []
    for i, (mask, y) in enumerate(kept):
        other = np.delete(auc_mat, i, axis=0)
        signs = []
        for j in range(len(static)):
            mean_auc = np.nanmean(other[:, j])
            signs.append(0 if np.isnan(mean_auc) else int(np.sign(mean_auc - 0.5)))
        score = validation.combine_additive(
            [pct[name][mask] for name in static], signs)
        out.append(stats.rank_auc(score, y))
    return out


# ------------------------------------------------------------------ main
def run() -> None:
    paths.ensure_dir(paths.OUT)
    repo_paths = dms.ensure_repos()

    U = env.load_fair_universe().set_index("hxb2_pos")
    esc = dms.escape_matrix(repo_paths["cd4"])

    robust = U["cluster_robustness"].to_numpy()
    exposure = U["rel_sasa"].to_numpy()

    # label-free scores, computed once on all positions
    static = {
        "conservation": robust,
        "exposure": exposure,
        "product": robust * exposure,
        "stratified_rank": stratified_rank(robust, exposure),
        "exposure_residual": exposure_residual(robust, exposure),
    }

    antibodies = list(esc.columns)
    X_add = np.column_stack([robust, exposure])
    X_int = np.column_stack([robust, exposure, robust * exposure])

    rows = []
    per_ab = {name: [] for name in list(static) + ["logit_additive", "logit_interaction"]}
    kept = []  # (mask, labels) per scored antibody, aligned with per_ab lists
    for ab in antibodies:
        series = U.index.to_series().map(esc[ab])
        series.index = U.index
        mask, y = modeling.antibody_labels(series)
        if y.sum() == 0 or y.sum() == len(y):
            continue

        # static methods
        for name, s in static.items():
            per_ab[name].append(stats.rank_auc(s[mask], y))

        # leave-one-antibody-out logistic models
        for name, X in (("logit_additive", X_add), ("logit_interaction", X_int)):
            train_X, train_y = [], []
            for other in antibodies:
                if other == ab:
                    continue
                s_o = U.index.to_series().map(esc[other])
                s_o.index = U.index
                m_o, y_o = modeling.antibody_labels(s_o)
                train_X.append(X[m_o])
                train_y.append(y_o)
            Xtr = np.vstack(train_X)
            ytr = np.concatenate(train_y)
            Xtr_s, Xte_s = modeling.standardize(Xtr, X[mask])
            w = modeling.fit_logistic(Xtr_s, ytr)
            per_ab[name].append(stats.rank_auc(modeling.predict_logistic(w, Xte_s), y))

        kept.append((mask, y))

    # Additive rank-sum ensemble: each factor's direction is learned on the
    # other antibodies, so it is never fitted on the antibody it scores.
    per_ab["rank_additive"] = additive_rank_aucs(static, per_ab, kept)

    methods = list(per_ab)
    for name in methods:
        arr = np.array(per_ab[name])
        n_above = int((arr > 0.5).sum())
        rows.append({"method": name, "mean_auc": np.nanmean(arr),
                     "median_auc": np.nanmedian(arr), "sd": np.nanstd(arr),
                     "n_antibodies": len(arr), "n_above_chance": n_above,
                     # one-sided sign test over antibodies; they share positions,
                     # so this is optimistic, not a family-wise claim
                     "sign_p": stats.sign_test_p(n_above, len(arr)),
                     # what this many antibodies could resolve at 70% consistency
                     "power_0.7": stats.sign_test_power(0.7, len(arr))})
    res = pd.DataFrame(rows).sort_values("mean_auc", ascending=False)
    res["q"] = stats.bh_qvalues(res["sign_p"].to_numpy())
    res.to_csv(os.path.join(paths.OUT, "stratified_model.csv"), index=False)

    print(f"Positions: {len(U)}; antibodies: {len(antibodies)}")
    print(f"{'method':20s} {'mean_auc':>8s} {'median':>7s} {'sd':>6s} {'>0.5':>5s}")
    for _, r in res.iterrows():
        print(f"{r['method']:20s} {r['mean_auc']:8.3f} {r['median_auc']:7.3f} "
              f"{r['sd']:6.3f} {int(r['n_above_chance']):3d}/{int(r['n_antibodies'])}")

    # report
    lines = ["# Stratified-model comparison (DMS escape, leave-one-antibody-out)", "",
             f"Universe: {len(U)} HxB2 positions; {len(antibodies)} antibodies; chance AUC 0.5.", "",
             res.to_markdown(index=False), "",
             "All methods are at or near chance if mean_auc ~ 0.5. A method is only",
             "credible if it beats 0.5 out of sample and across most antibodies.",
             "sign_p is a one-sided sign test over antibodies; they share positions,",
             "so it is optimistic. power_0.7 is the largest per-antibody win rate",
             "this many antibodies could resolve at 0.05.", ""]
    with open(os.path.join(paths.OUT, "stratified_report.md"), "w") as fh:
        fh.write("\n".join(lines))

    # plot
    plt = plotting.pyplot()

    fig, ax = plt.subplots(figsize=(9, 4.6))
    ax.bar(res["method"], res["mean_auc"], yerr=res["sd"], capsize=3,
           color="#1f4e79", alpha=0.85)
    ax.axhline(0.5, ls="--", c="k", lw=0.8, label="chance")
    ax.set_ylabel("mean AUC across antibodies")
    ax.set_ylim(0.3, 0.75)
    ax.set_title("Can any conservation/exposure combination predict DMS escape?")
    ax.legend()
    plt.setp(ax.get_xticklabels(), rotation=30, ha="right", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(paths.OUT, "stratified_model.png"), dpi=140)
    plt.close(fig)
    print("\nWrote outputs/stratified_model.csv, stratified_report.md, stratified_model.png")
