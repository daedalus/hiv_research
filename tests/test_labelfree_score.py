"""Tests for the label-free structural score tool (network-free).

Covers the pure functions of tools/labelfree_structural_score.py: the glycan
occlusion proxy and the within-stratum AUC control.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import labelfree_structural_score as lfs  # noqa: E402
from src.lib import stats  # noqa: E402


def test_glycan_occlusion_hand_derived():
    d = np.array([0.0, lfs.GLYCAN_DECAY, 2 * lfs.GLYCAN_DECAY])
    occ = lfs.glycan_occlusion(d)
    assert occ[0] == pytest.approx(1.0)
    assert occ[1] == pytest.approx(np.exp(-1))
    assert occ[2] == pytest.approx(np.exp(-2))
    # monotone decreasing in distance
    assert occ[0] > occ[1] > occ[2]


def test_stratified_auc_removes_between_stratum_signal():
    # stratum A: labels ascend with the score (within AUC 1);
    # stratum B: labels descend (within AUC 0).
    score = np.array([0.0, 3.0, 1.0, 2.0])
    labels = np.array([0, 1, 1, 0])
    strata = np.array([0, 0, 1, 1])
    # globally B's positive (1) outranks A's negative (0): AUC 0.75
    assert stats.rank_auc(score, labels) == pytest.approx(0.75)
    # within strata the opposite directions cancel: (1 + 0) / 2
    assert lfs.stratified_auc(score, labels, strata) == pytest.approx(0.5)


def test_stratified_auc_degenerate_strata():
    # a stratum with a single label class is skipped; none left -> nan
    score = np.array([0.1, 0.2, 0.3])
    labels = np.array([1, 1, 0])
    strata = np.array([0, 0, 1])
    assert np.isnan(lfs.stratified_auc(score, labels, strata))
    # one stratum with both classes: positives (0.1, 0.2) never outrank the
    # negative (0.3) -> AUC 0
    strata = np.array([0, 0, 0])
    assert lfs.stratified_auc(score, labels, strata) == pytest.approx(0.0)
