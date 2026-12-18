"""Tests for the untargeted vulnerability atlas tool (network-free)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import env_untargeted_atlas as atlas  # noqa: E402


def test_candidate_score_hand_derived():
    # conserved x exposed x glycan-clear x untargeted
    s = atlas.candidate_score(
        robustness=np.array([1.0, 0.5, 1.0, 1.0]),
        exposure=np.array([1.0, 1.0, 0.5, 1.0]),
        occlusion=np.array([0.0, 0.0, 0.0, 0.8]),
        contact=np.array([0, 0, 0, 0]))
    assert s[0] == pytest.approx(1.0)
    assert s[1] == pytest.approx(0.5)
    assert s[2] == pytest.approx(0.5)
    assert s[3] == pytest.approx(0.2)
    # a contacted position scores zero regardless of everything else
    assert atlas.candidate_score([1.0], [1.0], [0.0], [1])[0] == 0.0


def test_patches_splits_on_gaps():
    assert atlas.patches([1, 2, 4, 5, 6, 20]) == [[1, 2, 4, 5, 6], [20]]
    assert atlas.patches([]) == []
    assert atlas.patches([7]) == [[7]]
