"""Rank-based metrics and multiple-testing helpers."""
from __future__ import annotations

import numpy as np
from scipy.stats import rankdata


def rank_auc(scores: np.ndarray, labels: np.ndarray) -> float:
    """ROC AUC via the Mann-Whitney rank statistic (ties handled by rankdata)."""
    labels = np.asarray(labels).astype(int)
    pos = labels == 1
    n_pos, n_neg = int(pos.sum()), int((~pos).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    ranks = rankdata(scores)
    return float((ranks[pos].sum() - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg))


def spearman(a, b) -> float:
    """Spearman rank correlation with ties averaged; nan if either side is constant.

    Example: spearman([1, 2, 3], [3, 2, 1]) == -1.0
    """
    ra, rb = rankdata(a), rankdata(b)
    if np.std(ra) == 0 or np.std(rb) == 0:
        return float("nan")
    return float(np.corrcoef(ra, rb)[0, 1])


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


def cmh_test(a, b, c, d):
    """Cochran-Mantel-Haenszel test over strata (axis 0; extra axes batch).

    a, b, c, d are the per-stratum 2x2 cells: (cases exposed), (cases
    unexposed), (controls exposed), (controls unexposed). Returns
    (chi2, p, sign); sign > 0 means cases carry the exposure more than
    expected. Strata with a null odds ratio contribute nothing, so pure
    confounding gives chi2 == 0.
    Example: cmh_test([1, 81], [9, 9], [9, 9], [81, 1]) -> (0.0, 1.0, 0.0).
    """
    from scipy.stats import chi2 as chi2_dist

    a, b, c, d = (np.asarray(x, dtype=float) for x in (a, b, c, d))
    n = a + b + c + d
    exposed, cases = a + b, a + c
    safe_n = np.where(n > 0, n, 1.0)
    expected = exposed * cases / safe_n
    variance = np.where(
        n > 1,
        exposed * cases * (n - exposed) * (n - cases) / (safe_n ** 2 * np.maximum(n - 1, 1)),
        0.0)
    delta = (a - expected).sum(axis=0)
    total_var = variance.sum(axis=0)
    stat = np.where(total_var > 0, delta ** 2 / np.where(total_var > 0, total_var, 1.0), 0.0)
    p = chi2_dist.sf(stat, 1)
    sign = np.sign(delta)
    if stat.ndim == 0:
        return float(stat), float(p), float(sign)
    return stat, p, sign


def bootstrap_ci(values, n_boot: int = 2000, seed: int = 0) -> tuple[float, float]:
    """95% bootstrap CI of the mean (resampling the input values)."""
    vals = np.asarray([v for v in values if not np.isnan(v)], dtype=float)
    if len(vals) == 0:
        return (float("nan"), float("nan"))
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(vals), size=(n_boot, len(vals)))
    means = vals[idx].mean(axis=1)
    return (float(np.quantile(means, 0.025)), float(np.quantile(means, 0.975)))
