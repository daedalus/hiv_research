"""Feature attribution and ensemble comparison, with the controls run first.

Ported from the fuzzer's offline attribution harness: every factor is scored
by rank AUC against a binary label, a permutation p and a BH q; two ways of
combining the factors are then compared on held-out groups::

    product   = prod_f rank_pct_f              (what a multiplicative score does)
    additive  = sum_f sign_f * rank_pct_f       (signs learned on other groups)

The point is the failure mode: when factors disagree in direction the product
cancels, and no amount of per-factor significance shows it. The additive
combination is sign-oriented by leave-one-group-out AUCs, so the sign is never
fitted on the data it scores.

Controls (AGENTS rule 19) run before any number is returned:
  - rank control: AUC equals the Mann-Whitney formula from tied ranks,
    computed here independently of the implementation under test.
  - null control: permutation AUCs must straddle 0.5, or the AUC itself
    is miscomputed and the table is refused.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from . import stats

# The permutation null must straddle a coin flip, or the AUC is miscomputed.
NULL_MEDIAN_TOL = 0.1
_NULL_Q = (0.05, 0.95)
_NULL_PERMS = 200


def rank_percentiles(x) -> np.ndarray:
    """Percentile of each value in [0, 1), ties averaged (label-free)."""
    x = np.asarray(x, dtype=float)
    return (rankdata(x) - 0.5) / len(x)


def combine_product(ranks) -> np.ndarray:
    """Elementwise product across factors (a multiplicative score)."""
    return np.vstack([np.asarray(r, float) for r in ranks]).prod(axis=0)


def combine_additive(ranks, signs) -> np.ndarray:
    """Sign-oriented sum across factors (an additive rank score)."""
    arr = np.vstack([np.asarray(r, float) for r in ranks])
    return (arr * np.asarray(signs, float)[:, None]).sum(axis=0)


def _mann_whitney(scores, y) -> float:
    """AUC straight from tied ranks, independent of stats.rank_auc."""
    ranks = rankdata(scores)
    pos = np.asarray(y) == 1
    n_pos, n_neg = int(pos.sum()), int((~pos).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    return float((ranks[pos].sum() - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg))


def _check_rank(name: str, scores, y) -> None:
    got, ref = stats.rank_auc(scores, y), _mann_whitney(scores, y)
    if not np.isclose(got, ref):
        raise RuntimeError(
            f"rank control failed for {name!r}: AUC {got:.4f} != Mann-Whitney {ref:.4f}")


def _check_null(name: str, scores, y, n_perm: int, seed: int) -> None:
    """The permutation AUCs must straddle 0.5; otherwise the AUC is broken."""
    ranks = rankdata(scores)
    n_pos = int((np.asarray(y) == 1).sum())
    n_neg = len(y) - n_pos
    offset = n_pos * (n_pos + 1) / 2
    rng = np.random.default_rng(seed)
    null = np.array([
        (ranks[rng.permutation(len(ranks))[:n_pos]].sum() - offset) / (n_pos * n_neg)
        for _ in range(min(n_perm, _NULL_PERMS))])
    lo, hi = np.quantile(null, _NULL_Q)
    if not (lo - NULL_MEDIAN_TOL <= 0.5 <= hi + NULL_MEDIAN_TOL):
        raise RuntimeError(
            f"null control failed for {name!r}: permutation AUCs in [{lo:.3f}, {hi:.3f}]")


def feature_table(scores: dict[str, np.ndarray], y, n_perm: int = 1000,
                  seed: int = 0) -> pd.DataFrame:
    """Per-feature rank AUC, permutation p and BH q (controls first).

    Returns columns ``feature, auc, p, q``; with one class present every
    statistic is nan instead of a fake number.
    """
    y = np.asarray(y).astype(int)
    scores = {name: np.asarray(s, dtype=float) for name, s in scores.items()}
    two_class = 0 < y.sum() < len(y)
    if two_class:
        for name, s in scores.items():
            _check_rank(name, s, y)
            _check_null(name, s, y, n_perm, seed)

    rows = []
    for name, s in scores.items():
        rows.append({
            "feature": name,
            "auc": stats.rank_auc(s, y) if two_class else float("nan"),
            "p": stats.permutation_auc_p(s, y, n_perm=n_perm, seed=seed) if two_class
            else float("nan"),
        })
    out = pd.DataFrame(rows)
    q = stats.bh_qvalues(out["p"].to_numpy())
    out["q"] = np.where(out["p"].isna(), np.nan, q)
    return out


def loo_signs(scores: dict[str, np.ndarray], y, groups) -> dict[str, np.ndarray]:
    """Per factor, its direction learned on every group but the held-out one.

    Returns one sign array per factor, aligned with ``np.unique(groups)``:
    +1 if the factor ranks positives high elsewhere, -1 if low, 0 if it
    carries no direction (constant or undefined AUC). Needs >= 2 groups,
    otherwise nothing can be held out.
    """
    y = np.asarray(y).astype(int)
    groups = np.asarray(groups)
    uniq = np.unique(groups)
    if len(uniq) < 2:
        raise ValueError("loo_signs needs at least 2 groups to learn a sign from")
    out = {}
    for name, s in scores.items():
        s = np.asarray(s, dtype=float)
        signs = []
        for g in uniq:
            train = groups != g
            auc = stats.rank_auc(s[train], y[train])
            signs.append(0 if np.isnan(auc) else int(np.sign(auc - 0.5)))
        out[name] = np.array(signs, dtype=int)
    return out


def ensemble_table(scores: dict[str, np.ndarray], y, groups) -> pd.DataFrame:
    """Product vs additive rank ensemble, scored per held-out group.

    Columns: ``group, n_pos, auc_product, auc_additive``. Signs for the
    additive score come from the other groups only (``loo_signs``).
    """
    y = np.asarray(y).astype(int)
    groups = np.asarray(groups)
    uniq = np.unique(groups)
    if len(uniq) < 2:
        raise ValueError("ensemble_table needs at least 2 groups to hold one out")
    ranks = {name: rank_percentiles(s) for name, s in scores.items()}
    signs = loo_signs(scores, y, groups)

    rows = []
    for j, g in enumerate(uniq):
        mask = groups == g
        if len(np.unique(y[mask])) < 2:
            continue
        rows.append({
            "group": g,
            "n_pos": int(y[mask].sum()),
            "auc_product": stats.rank_auc(
                combine_product([r[mask] for r in ranks.values()]), y[mask]),
            "auc_additive": stats.rank_auc(
                combine_additive([r[mask] for r in ranks.values()],
                                 [s[j] for s in signs.values()]), y[mask]),
        })
    return pd.DataFrame(rows)
