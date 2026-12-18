"""Tests for tools/track1d_discriminator.py (pure functions, no data files)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import track1d_discriminator as td  # noqa: E402
from src.lib import stats  # noqa: E402


def test_stratified_auc_single_stratum_is_rank_auc():
    x = np.array([1.0, 4.0, 2.0, 3.0])
    y = np.array([0, 1, 0, 1])
    assert td.stratified_auc(x, y, np.zeros(4)) == pytest.approx(stats.rank_auc(x, y))


def test_stratified_auc_removes_a_stratum_confound():
    # x is shifted between strata and y prevalence differs, so the pooled AUC
    # is inflated; within every stratum the AUC is exactly 0.5.
    x = np.array([0.0, 1.0, 2.0, 10.0, 11.0, 12.0])
    y = np.array([0, 1, 0, 1, 0, 1])
    strata = np.array([0, 0, 0, 1, 1, 1])
    assert stats.rank_auc(x, y) > 0.6
    assert td.stratified_auc(x, y, strata) == pytest.approx(0.5)


def test_interaction_auc_separates_when_only_the_high_half_does():
    cons = np.array([0.0] * 5 + [1.0] * 5)
    x = np.array([1.0, 2, 3, 4, 5, 10, 11, 12, 13, 14])
    y = np.array([0, 1, 0, 1, 0, 0, 0, 0, 1, 1])
    # low half AUC 0.5, high half AUC 1.0
    assert td.interaction_auc(x, y, cons) == pytest.approx(0.5)


def test_interaction_auc_degenerate_half_is_nan():
    cons = np.array([0.0, 0.0, 1.0, 1.0])
    assert np.isnan(td.interaction_auc(np.arange(4.0), np.zeros(4), cons))


def test_joint_null_is_centred_and_keeps_joint_order():
    # two antibodies with identical labels: the joint shuffle must keep them
    # identical, so the null is the same as for one antibody.
    rng = np.random.default_rng(1)
    x = rng.normal(size=60)
    cons = rng.uniform(size=60)
    y = (rng.uniform(size=60) > 0.5).astype(int)
    null = td.joint_null(x, [y, y.copy()], cons, n_perm=60, seed=3)
    assert abs(null.mean()) < 0.15
    assert null.std() > 0
