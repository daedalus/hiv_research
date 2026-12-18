#!/usr/bin/env python3
"""Conditional mutation effects in the HIVdb phenotype data.

Question: which mutations have an independent effect on drug susceptibility
comparable to the established major mutations while sitting outside a major
position - and do they validate on held-out isolates?

Model: for one drug class each isolate is a sparse allele vector from the
HIVdb P columns (a letter means that amino acid is present, "-" is wild type,
mixtures contribute each letter). Ridge regression of log10 fold-change on the
alleles, standardised and with the penalty chosen by 5-fold cross-validation
by isolate, estimates each allele's effect conditional on the others. A
candidate is "unlisted" when its position is not a major position in the
HIVdb major-mutation handout (the same figure family as the IAS-USA list).
Validation refits without the candidate on the training folds and compares
MAE on held-out carriers; the background control regresses out every listed
major position first and asks whether the candidate still tracks the
out-of-sample residual (permutation p).

This is a conditional association, not a causal claim: isolates are
observational, mutations are linked, and the phenotype is one assay.

Usage:
    python tools/hivdb_mutation_effects.py [--data-dir data/hivdb]
        [--classes nrti nnrti pi ini] [--min-count 20] [--top 8]
        [--folds 5] [--seed 0]

Outputs:
    outputs/hivdb_mutation_effects.csv   one row per class and candidate
"""
from __future__ import annotations

import argparse
import os
import sys

# The linear-algebra kernels here are small; many-threaded OpenBLAS is
# thousands of times slower on them (measured: 35 solves of a 224x224 system
# in 0.015 s at 1 thread vs 30 s at 8). Pin one thread unless the user chose.
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src.lib import paths, stats  # noqa: E402

ALPHABET = frozenset("ACDEFGHIKLMNPQRSTVWY")
# Major-mutation positions from the HIVdb handout "Major HIV-1 Drug Resistance
# Mutations" (updated 2024-03-28), the mutation set the IAS-USA figure tracks.
# Class-level positions only: a mutation at a major position is never called
# unlisted, which is conservative.
MAJOR_POS = {
    "nrti": frozenset({41, 62, 65, 67, 69, 70, 74, 75, 77, 115, 116, 151,
                       184, 210, 215, 219}),
    "nnrti": frozenset({100, 101, 103, 106, 181, 188, 190, 227, 230}),
    "pi": frozenset({32, 46, 47, 48, 50, 54, 76, 82, 84, 88, 90}),
    "ini": frozenset({66, 92, 118, 138, 140, 143, 148, 155, 263}),
}
CLASSES = tuple(MAJOR_POS)
# "Additional mutations" named in the same HIVdb handout, plus every position
# named in the IAS-USA 2025 article text. The major table alone omits
# established IAS-USA majors (D30N, L33F), so a candidate must avoid all of
# these to count as unlisted.
HANDOUT_ADDITIONAL = {
    "nrti": frozenset({62, 65, 70, 74}),
    "nnrti": frozenset({98, 138, 188, 190, 225, 234, 318}),
    "pi": frozenset({10, 11, 20, 23, 33, 43, 53, 58, 71, 73, 74, 83, 89}),
    "ini": frozenset(),
}
IAS_TEXT_POS = frozenset({
    10, 11, 20, 24, 30, 32, 33, 36, 41, 44, 46, 47, 48, 50, 54, 56, 62, 65,
    66, 67, 69, 70, 74, 75, 76, 77, 82, 84, 88, 89, 92, 97, 98, 100, 101,
    103, 106, 107, 116, 118, 121, 138, 140, 143, 147, 148, 151, 155, 163,
    179, 181, 184, 188, 190, 208, 210, 215, 219, 221, 227, 230, 232, 234,
    263, 318})
ALPHAS = (1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0)
META_COLS = frozenset({"SeqID", "CompMutList", "LEN"})
MIN_CARRIERS = 5


def is_listed(position: int, cls: str) -> bool:
    """True if the position is named by the handout or the IAS-USA text."""
    return (position in MAJOR_POS[cls]
            or position in HANDOUT_ADDITIONAL[cls]
            or position in IAS_TEXT_POS)


def load_class(data_dir: str, cls: str) -> pd.DataFrame:
    """One filtered HIVdb genotype-phenotype table; clear error when absent."""
    path = os.path.join(data_dir, f"hivdb_genopheno_{cls}_filtered.tsv")
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"{path} not found - run tools/fetch_hivdb.py first")
    return pd.read_csv(path, sep="\t")


def allele_matrix(df: pd.DataFrame, min_count: int = 20):
    """(X, names, positions): one indicator per observed amino acid allele.

    A cell may hold a mixture ("IV") or wild-type/missing tokens ("-", ".",
    "#", "X"); only the 20 standard amino acids become features, and a letter
    must occur in at least ``min_count`` isolates to be kept.
    """
    parts, names, positions = [], [], []
    columns = sorted((int(c[1:]), c) for c in df.columns
                     if c.startswith("P") and c[1:].isdigit())
    for pos, col in columns:
        letters = df[col].fillna("-").astype(str).map(
            lambda s: "".join(sorted(set(s) & ALPHABET)))
        for letter in sorted(set("".join(letters))):
            indicator = letters.str.contains(letter, regex=False).to_numpy(float)
            if indicator.sum() >= min_count:
                parts.append(indicator)
                names.append(f"{pos}{letter}")
                positions.append(pos)
    X = np.column_stack(parts) if parts else np.zeros((len(df), 0))
    return X, names, positions


def ridge_fit(X: np.ndarray, y: np.ndarray, alpha: float):
    """Standardised ridge with an unpenalised intercept; returns (coef, b)."""
    mu, sd = X.mean(axis=0), X.std(axis=0)
    sd[sd == 0] = 1.0
    Z = (X - mu) / sd
    y_mean = y.mean()
    coef = np.linalg.solve(Z.T @ Z + alpha * np.eye(Z.shape[1]), Z.T @ (y - y_mean))
    return coef / sd, float(y_mean - (mu / sd) @ coef)


def cv_alpha(X: np.ndarray, y: np.ndarray, alphas=ALPHAS, folds: int = 5,
             seed: int = 0) -> tuple[float, float]:
    """Penalty with the lowest 5-fold MAE, and that MAE."""
    fold = np.empty(len(y), dtype=int)
    fold[np.random.default_rng(seed).permutation(len(y))] = np.arange(len(y)) % folds
    best = (float("nan"), float("inf"))
    for alpha in alphas:
        errs = []
        for f in range(folds):
            test, train = fold == f, fold != f
            if not test.any() or not train.any():
                continue
            coef, b = ridge_fit(X[train], y[train], alpha)
            errs.append(np.abs(X[test] @ coef + b - y[test]).mean())
        mae = float(np.mean(errs))
        if mae < best[1]:
            best = (alpha, mae)
    return best


def response(df: pd.DataFrame, drug: str) -> tuple[np.ndarray, np.ndarray]:
    """(row mask, log10 fold-change clipped at 0.1) for one drug."""
    ok = df[drug].notna().to_numpy()
    y = np.log10(np.clip(df.loc[ok, drug].to_numpy(float), 0.1, None))
    return ok, y


def class_effects(df: pd.DataFrame, min_count: int = 20, folds: int = 5,
                  seed: int = 0):
    """(X, names, positions, drugs, effects[allele, drug], alphas)."""
    X, names, positions = allele_matrix(df, min_count)
    drugs = [c for c in df.columns if c not in META_COLS
             and not (c.startswith("P") and c[1:].isdigit())]
    effects = np.full((len(names), len(drugs)), np.nan)
    alphas = {}
    for d, drug in enumerate(drugs):
        ok, y = response(df, drug)
        alpha, _ = cv_alpha(X[ok], y, folds=folds, seed=seed)
        coef, _ = ridge_fit(X[ok], y, alpha)
        effects[:, d] = coef
        alphas[drug] = alpha
    return X, names, positions, drugs, effects, alphas


def heldout_gain(X: np.ndarray, y: np.ndarray, feature: int, folds: int = 5,
                 seed: int = 0) -> tuple[float, int]:
    """Mean held-out MAE reduction on carriers when the allele is kept.

    Positive means the candidate carries predictive signal the other alleles
    do not; each fold refits with and without it and scores the same carriers.
    """
    fold = np.empty(len(y), dtype=int)
    fold[np.random.default_rng(seed).permutation(len(y))] = np.arange(len(y)) % folds
    gains = []
    for f in range(folds):
        test, train = fold == f, fold != f
        if not test.any() or not train.any():
            continue
        alpha, _ = cv_alpha(X[train], y[train], folds=folds, seed=seed)
        coef, b = ridge_fit(X[train], y[train], alpha)
        keep = np.ones(X.shape[1], bool)
        keep[feature] = False
        coef_r, b_r = ridge_fit(X[train][:, keep], y[train], alpha)
        carriers = test & (X[:, feature] > 0)
        if carriers.sum() < MIN_CARRIERS:
            continue
        mae_full = np.abs(X[carriers] @ coef + b - y[carriers]).mean()
        mae_red = np.abs(X[carriers][:, keep] @ coef_r + b_r - y[carriers]).mean()
        gains.append(mae_red - mae_full)
    return (float(np.mean(gains)) if gains else float("nan")), len(gains)


def residual_test(X: np.ndarray, y: np.ndarray, feature: int,
                  major_mask: np.ndarray, folds: int = 5, seed: int = 0,
                  reps: int = 500, alpha: float = 10.0) -> tuple[float, float]:
    """Out-of-sample association of the candidate with the residual.

    The residual comes from a ridge fit on the listed major positions only, so
    a candidate that merely tracks a major mutation cannot score. The
    permutation null shuffles the candidate indicator.
    """
    fold = np.empty(len(y), dtype=int)
    fold[np.random.default_rng(seed).permutation(len(y))] = np.arange(len(y)) % folds
    resid = np.empty(len(y))
    for f in range(folds):
        test, train = fold == f, fold != f
        if not test.any() or not train.any():
            continue
        if major_mask.any():
            coef, b = ridge_fit(X[train][:, major_mask], y[train], alpha)
            resid[test] = y[test] - (X[test][:, major_mask] @ coef + b)
        else:
            resid[test] = y[test] - y[train].mean()
    x = X[:, feature]
    rho = stats.spearman(resid, x)
    rng = np.random.default_rng(seed)
    null = np.array([stats.spearman(resid, rng.permutation(x)) for _ in range(reps)])
    p = float((np.abs(null) >= abs(rho)).mean())
    return float(rho), p


def analyse_class(df: pd.DataFrame, cls: str, min_count: int = 20,
                  top: int = 8, folds: int = 5, seed: int = 0) -> list[dict]:
    """Candidate table for one class: top unlisted alleles with both controls."""
    X, names, positions, drugs, effects, _ = class_effects(
        df, min_count, folds, seed)
    if not names:
        return []
    max_abs = np.nanmax(np.abs(effects), axis=1)
    major_mask = np.array([is_listed(p, cls) for p in positions])
    listed_best = max_abs[major_mask].max() if major_mask.any() else float("nan")
    candidates = [i for i in range(len(names)) if not major_mask[i]]
    candidates.sort(key=lambda i: -max_abs[i])
    rows = []
    for i in candidates[:top]:
        d = int(np.nanargmax(np.abs(effects[i])))
        drug = drugs[d]
        ok, y = response(df, drug)
        gain, n_folds = heldout_gain(X[ok], y, i, folds, seed)
        rho, p = residual_test(X[ok], y, i, major_mask, folds, seed)
        rows.append({
            "class": cls, "mutation": names[i], "position": positions[i],
            "prevalence": float(X[:, i].mean()),
            "max_abs_coef": float(max_abs[i]), "best_drug": drug,
            "best_coef": float(effects[i, d]),
            "top_listed_max_abs": float(listed_best),
            "heldout_mae_gain": gain, "heldout_folds": n_folds,
            "residual_rho": rho, "residual_p": p,
        })
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data-dir", default=os.path.join("data", "hivdb"))
    ap.add_argument("--classes", nargs="+", choices=CLASSES, default=list(CLASSES))
    ap.add_argument("--min-count", type=int, default=20)
    ap.add_argument("--top", type=int, default=8)
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    rows = []
    for cls in args.classes:
        df = load_class(args.data_dir, cls)
        cls_rows = analyse_class(df, cls, args.min_count, args.top,
                                 args.folds, args.seed)
        rows.extend(cls_rows)
        print(f"\n[{cls}] {len(df)} isolates; "
              f"top listed max |coef| {cls_rows[0]['top_listed_max_abs']:.3f}")
        print(f"  {'allele':8s} {'prev':>6s} {'max|coef|':>9s} {'drug':>5s} "
              f"{'heldout gain':>12s} {'resid rho':>9s} {'p':>6s}")
        for r in cls_rows:
            print(f"  {r['mutation']:8s} {r['prevalence']:6.3f} "
                  f"{r['max_abs_coef']:9.3f} {r['best_drug']:>5s} "
                  f"{r['heldout_mae_gain']:12.4f} {r['residual_rho']:9.3f} "
                  f"{r['residual_p']:6.3f}")

    paths.ensure_dir(paths.OUT)
    out = os.path.join(paths.OUT, "hivdb_mutation_effects.csv")
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
