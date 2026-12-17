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
    python -m src.stratified_model
Outputs:
    outputs/stratified_model.csv, outputs/stratified_report.md,
    outputs/stratified_model.png
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from . import dms_validation as dv

OUT = os.path.join(os.path.dirname(__file__), "..", "outputs")
SIGNALS = ["cluster_robustness", "rel_sasa"]
L2 = 1.0
N_STRATA = 10


# ------------------------------------------------------------------ helpers
def rank_auc(scores: np.ndarray, labels: np.ndarray) -> float:
    """ROC AUC via the Mann-Whitney rank statistic (ties handled by rankdata)."""
    labels = np.asarray(labels).astype(int)
    pos = labels == 1
    n_pos, n_neg = int(pos.sum()), int((~pos).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    ranks = rankdata(scores)
    return float((ranks[pos].sum() - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg))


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


def standardize(X_train: np.ndarray, X_test: np.ndarray):
    mu = X_train.mean(axis=0)
    sd = X_train.std(axis=0)
    sd[sd == 0] = 1.0
    return (X_train - mu) / sd, (X_test - mu) / sd


def fit_logistic(X: np.ndarray, y: np.ndarray, l2: float = L2, iters: int = 50):
    """L2-regularised logistic regression by Newton/IRLS; intercept unpenalised."""
    Xb = np.column_stack([np.ones(len(X)), X])
    w = np.zeros(Xb.shape[1])
    pen = l2 * np.eye(Xb.shape[1])
    pen[0, 0] = 0.0
    for _ in range(iters):
        p = 1.0 / (1.0 + np.exp(-(Xb @ w)))
        W = np.clip(p * (1 - p), 1e-9, None)
        grad = Xb.T @ (y - p) - pen @ w
        H = Xb.T @ (Xb * W[:, None]) + pen
        step = np.linalg.solve(H, grad)
        w += step
        if np.max(np.abs(step)) < 1e-8:
            break
    return w


def predict_logistic(w: np.ndarray, X: np.ndarray) -> np.ndarray:
    Xb = np.column_stack([np.ones(len(X)), X])
    return 1.0 / (1.0 + np.exp(-(Xb @ w)))


def antibody_labels(series: pd.Series) -> tuple[np.ndarray, np.ndarray]:
    """Return (mask, binary top-quartile labels) for one antibody's escape values."""
    mask = series.notna().to_numpy()
    vals = series[mask]
    q = vals.quantile(0.75)
    y = (vals >= q).to_numpy().astype(int)
    return mask, y


# ------------------------------------------------------------------ main
def main() -> None:
    os.makedirs(OUT, exist_ok=True)
    paths = dv.ensure_repos()

    vuln = pd.read_csv(os.path.join(OUT, "env_vulnerability.csv"))
    vuln["hxb2_pos"] = vuln["hxb2_pos"].astype(int)
    U = vuln.dropna(subset=["rel_sasa", "cluster_robustness"]).set_index("hxb2_pos")
    esc = dv.escape_matrix(paths["cd4"])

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
    for ab in antibodies:
        series = U.index.to_series().map(esc[ab])
        series.index = U.index
        mask, y = antibody_labels(series)
        if y.sum() == 0 or y.sum() == len(y):
            continue

        # static methods
        for name, s in static.items():
            per_ab[name].append(rank_auc(s[mask], y))

        # leave-one-antibody-out logistic models
        for name, X in (("logit_additive", X_add), ("logit_interaction", X_int)):
            train_X, train_y = [], []
            for other in antibodies:
                if other == ab:
                    continue
                s_o = U.index.to_series().map(esc[other])
                s_o.index = U.index
                m_o, y_o = antibody_labels(s_o)
                train_X.append(X[m_o])
                train_y.append(y_o)
            Xtr = np.vstack(train_X)
            ytr = np.concatenate(train_y)
            Xtr_s, Xte_s = standardize(Xtr, X[mask])
            w = fit_logistic(Xtr_s, ytr)
            per_ab[name].append(rank_auc(predict_logistic(w, Xte_s), y))

    methods = list(per_ab)
    for name in methods:
        arr = np.array(per_ab[name])
        rows.append({"method": name, "mean_auc": np.nanmean(arr),
                     "median_auc": np.nanmedian(arr), "sd": np.nanstd(arr),
                     "n_antibodies": len(arr),
                     "n_above_chance": int((arr > 0.5).sum())})
    res = pd.DataFrame(rows).sort_values("mean_auc", ascending=False)
    res.to_csv(os.path.join(OUT, "stratified_model.csv"), index=False)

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
             "credible if it beats 0.5 out of sample and across most antibodies.", ""]
    with open(os.path.join(OUT, "stratified_report.md"), "w") as fh:
        fh.write("\n".join(lines))

    # plot
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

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
    fig.savefig(os.path.join(OUT, "stratified_model.png"), dpi=140)
    plt.close(fig)
    print("\nWrote outputs/stratified_model.csv, stratified_report.md, stratified_model.png")


if __name__ == "__main__":
    main()
