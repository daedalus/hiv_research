"""Network-free tests for the HIVdb mutation-effect tool in tools/."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import hivdb_mutation_effects as hx  # noqa: E402


def test_allele_matrix_cleans_tokens_and_thresholds():
    df = pd.DataFrame({
        "SeqID": ["a", "b", "c", "d"],
        "P184": ["-", "V", "IV", "."],
        "P41": ["-", "L", "-", "X#"],
        "P90": ["-", "-", "-", "-"],
    })
    X, names, positions = hx.allele_matrix(df, min_count=2)
    # 184V in b and c, 184I only in c; 41L only in b; junk tokens never count
    assert names == ["184V"]
    assert positions == [184]
    assert X[:, 0].tolist() == [0.0, 1.0, 1.0, 0.0]

    X_all, names_all, _ = hx.allele_matrix(df, min_count=1)
    assert names_all == ["41L", "184I", "184V"]
    assert X_all.shape == (4, 3)


def test_ridge_alpha_zero_matches_least_squares_predictions():
    rng = np.random.default_rng(0)
    X = rng.normal(size=(60, 4))
    y = X @ np.array([1.0, -2.0, 0.5, 3.0]) + 0.7 + rng.normal(0, 0.01, 60)
    coef, b = hx.ridge_fit(X, y, 0.0)
    ols = np.linalg.lstsq(np.column_stack([X, np.ones(len(X))]), y, rcond=None)[0]
    assert X @ coef + b == pytest.approx(X @ ols[:4] + ols[4])


def test_cv_alpha_is_deterministic_and_in_the_grid():
    rng = np.random.default_rng(1)
    X = rng.normal(size=(120, 3))
    y = 2.0 * X[:, 0] + rng.normal(0, 0.05, 120)
    first = hx.cv_alpha(X, y, folds=4, seed=7)
    assert first == hx.cv_alpha(X, y, folds=4, seed=7)
    assert first[0] in hx.ALPHAS and np.isfinite(first[1])


def test_heldout_gain_ranks_true_predictor_above_noise():
    rng = np.random.default_rng(2)
    n = 240
    x0 = rng.integers(0, 2, n).astype(float)
    noise = rng.integers(0, 2, n).astype(float)
    y = 3.0 * x0 + rng.normal(0, 0.2, n)
    X = np.column_stack([x0, noise])
    gain0, folds0 = hx.heldout_gain(X, y, 0, folds=4, seed=0)
    gain1, _ = hx.heldout_gain(X, y, 1, folds=4, seed=0)
    assert folds0 == 4
    assert gain0 > 0.1
    assert gain1 < gain0


def test_residual_test_rejects_proxy_and_accepts_independent_effect():
    rng = np.random.default_rng(3)
    n = 300
    x0 = rng.integers(0, 2, n).astype(float)
    proxy = x0.copy()                      # fully explained by the major allele
    independent = rng.integers(0, 2, n).astype(float)
    y = 3.0 * x0 + 2.0 * independent + rng.normal(0, 0.2, n)
    X = np.column_stack([x0, proxy, independent])
    major = np.array([True, False, False])

    rho_proxy, p_proxy = hx.residual_test(X, y, 1, major, folds=5, seed=0)
    assert abs(rho_proxy) < 0.2 and p_proxy > 0.05

    rho_ind, p_ind = hx.residual_test(X, y, 2, major, folds=5, seed=0)
    assert rho_ind > 0.3 and p_ind < 0.01


def test_major_positions_are_class_specific_ints():
    assert 184 in hx.MAJOR_POS["nrti"] and 184 not in hx.MAJOR_POS["pi"]
    assert 90 in hx.MAJOR_POS["pi"]
    assert 263 in hx.MAJOR_POS["ini"]
    for positions in hx.MAJOR_POS.values():
        assert positions and all(isinstance(p, int) for p in positions)


def test_listed_set_covers_handout_extras_and_ias_text():
    # D30N and L33F are IAS-USA majors but absent from the handout's major
    # table; they must still count as listed.
    assert hx.is_listed(30, "pi")
    assert hx.is_listed(33, "pi")
    assert hx.is_listed(184, "nrti")
    # a position named nowhere in either reference stays discoverable
    assert not hx.is_listed(64, "nrti")


def test_load_class_fails_clearly_when_missing(tmp_path):
    with pytest.raises(FileNotFoundError, match="fetch_hivdb"):
        hx.load_class(str(tmp_path), "nrti")


def test_response_clips_fold_change_at_a_tenth():
    df = pd.DataFrame({"D": [0.01, 1.0, 10.0]})
    ok, y = hx.response(df, "D")
    assert ok.all()
    assert y == pytest.approx([-1.0, 0.0, 1.0])


def test_class_effects_shapes():
    df = pd.DataFrame({
        "SeqID": list("abcd"),
        "P184": ["-", "V", "V", "-"],
        "XYZ": [1.0, 5.0, 4.0, 1.0],
    })
    X, names, positions, drugs, effects, alphas = hx.class_effects(
        df, min_count=2, folds=2)
    assert names == ["184V"] and positions == [184]
    assert drugs == ["XYZ"]
    assert effects.shape == (1, 1) and alphas["XYZ"] in hx.ALPHAS
