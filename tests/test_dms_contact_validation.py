"""Network-free tests for the DMS-contact analysis in tools/."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import dms_contact_validation as dcv  # noqa: E402


def _series():
    # 8 positions, top quartile = the two largest
    return pd.Series([1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0],
                     index=[10, 20, 30, 40, 50, 60, 70, 80])


def test_escape_hot_is_the_top_quartile():
    labels = dcv.escape_hot(_series())
    assert labels.tolist() == [0, 0, 0, 0, 0, 0, 1, 1]


def test_set_auc_exact_for_perfect_and_partial_sets():
    series = _series()
    assert dcv.set_auc(series, {70, 80}) == pytest.approx(1.0)
    # one hot, one cold: tied ranks are 7.5 (hot hit) and 3.5 (the other
    # positive, which is a cold position); AUC = (11 - 3) / 12
    assert dcv.set_auc(series, {70, 10}) == pytest.approx(2 / 3)


def test_permutation_p_bounds_and_determinism():
    series = _series()
    perfect = dcv.permutation_p(series, {70, 80}, n_perm=500, seed=0)
    cold = dcv.permutation_p(series, {10, 20}, n_perm=500, seed=0)
    assert 0.0 < perfect < 0.05
    assert cold > 0.5
    assert perfect == dcv.permutation_p(series, {70, 80}, n_perm=500, seed=0)


def test_permutation_p_needs_a_finite_auc():
    constant = pd.Series(np.ones(5), index=[1, 2, 3, 4, 5])
    assert np.isnan(dcv.permutation_p(constant, {1}, n_perm=10))
