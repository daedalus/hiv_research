"""Small numeric building blocks: standardisation, logistic regression, labels."""
from __future__ import annotations

import numpy as np
import pandas as pd

L2 = 1.0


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
