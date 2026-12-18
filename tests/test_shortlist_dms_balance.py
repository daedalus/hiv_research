"""Tests for the cross-track shortlist/DMS tool in tools/ (network-free)."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import shortlist_dms_balance as sb  # noqa: E402


def test_delta_auc_exact_two_positions():
    # labels [1, 0]: a constant uniform shortlist is AUC 0.5 (ties), the
    # balanced one ranks the positive first -> 1.0. Both label permutations
    # give |delta| = 0.5, exactly the observed one, so p = 1.
    auc_u, auc_b, p = sb.delta_auc([1, 0], [0, 0], [1, 0], n_perm=2, seed=0)
    assert auc_u == pytest.approx(0.5)
    assert auc_b == pytest.approx(1.0)
    assert p == pytest.approx(1.0)


def test_delta_auc_identical_shortlists_is_null():
    # same membership on both sides: the difference is 0 under every
    # permutation, so every null draw is at least the observed |0|
    first = [1, 0, 1, 0]
    auc_u, auc_b, p = sb.delta_auc([1, 1, 0, 0], first, first, n_perm=50, seed=0)
    assert auc_u == auc_b
    assert p == 1.0


def test_delta_auc_deterministic_and_bounded():
    args = ([1, 0, 1, 1, 0], [1, 1, 0, 0, 1], [0, 1, 1, 0, 1])
    first = sb.delta_auc(*args, n_perm=200, seed=0)
    assert first == sb.delta_auc(*args, n_perm=200, seed=0)
    assert all(0.0 <= v <= 1.0 for v in first)
