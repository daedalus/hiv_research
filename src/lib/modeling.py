"""Small numeric building blocks: standardisation, logistic regression, labels."""
from __future__ import annotations

from typing import NamedTuple

import numpy as np
import pandas as pd

L2 = 1.0

# Floor on the fitted prior strength: one pseudo-observation, so a unit with
# no evidence still has a proper prior instead of Beta(eps, eps).
MIN_STRENGTH = 1.0

# Ceiling for population pools: units judged identical still let a unit's own
# evidence outweigh the prior after about this many observations.
POOL_MAX_STRENGTH = 1000.0

_EPS = 1e-12


def standardize(X_train: np.ndarray, X_test: np.ndarray):
    """Standardise X_test with X_train's mean and sd (sd=0 -> 1)."""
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


class BlupFit(NamedTuple):
    """Shrunk rates, the fitted prior, and whether the fit is defined."""

    rate: np.ndarray
    mu: float
    m: float
    ok: bool


def beta_binomial_blup(successes, trials,
                       m_max: float = POOL_MAX_STRENGTH) -> BlupFit:
    """Empirical-Bayes BLUP for grouped Beta-Bernoulli rates.

    Each unit's rate is shrunk to ``(s_i + m mu) / (n_i + m)``: the prior is
    ``Beta(m mu, m (1 - mu))`` and its strength ``m`` is method-of-moments on
    the observed dispersion (Kleinman), not a tuning knob. Thin units move
    toward the mean, thick units keep their own evidence.

    Undefined fits (fewer than 2 units with evidence, mu at 0/1, no
    dispersion information) return the raw rates with ``ok=False`` and
    ``m=0``; units with no evidence get ``mu`` (nan when there is no mu).

    Args:
        successes: per-unit success counts (fractional allowed).
        trials: per-unit evidence; units with trials <= 0 are ignored.
        m_max: ceiling on the prior strength.
    """
    succ = np.asarray(successes, dtype=float)
    n = np.asarray(trials, dtype=float)
    live = n > 0
    safe_n = np.where(live, n, 1.0)
    raw = np.where(live, succ / safe_n, np.nan)

    if live.sum() < 2:
        mu = float(succ[live].sum() / n[live].sum()) if live.any() else float("nan")
        return BlupFit(np.where(live, raw, mu), mu, 0.0, False)

    big_n, total = float(n[live].sum()), float(succ[live].sum())
    mu = total / big_n
    v = mu * (1.0 - mu)
    units = int(live.sum())
    sq_n = float((n[live] ** 2).sum())
    denom = big_n - sq_n / big_n - (units - 1)
    disp = float(((succ[live] ** 2) / n[live]).sum()) - big_n * mu * mu

    if v <= _EPS or denom <= _EPS:
        return BlupFit(np.where(live, raw, mu), mu, 0.0, False)

    rho = (disp / v - (units - 1)) / denom
    rho = np.clip(rho, 1.0 / (1.0 + m_max), 1.0 / (1.0 + MIN_STRENGTH))
    m = float(np.clip(1.0 / rho - 1.0, MIN_STRENGTH, max(min(m_max, big_n), MIN_STRENGTH)))
    rate = np.where(live, (succ + m * mu) / (n + m), mu)
    return BlupFit(rate, float(mu), m, True)
