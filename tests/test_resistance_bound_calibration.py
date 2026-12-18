"""Tests for tools/resistance_bound_calibration.py (pure functions, no data)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import resistance_bound_calibration as rc  # noqa: E402


def test_position_endpoints_and_midpoint():
    # breadths 0.5/0.5: shared bound 0.5, independence 0.75
    assert rc.position(0.5, 0.5, 0.5) == pytest.approx(0.0)
    assert rc.position(0.5, 0.5, 0.75) == pytest.approx(1.0)
    assert rc.position(0.5, 0.5, 0.625) == pytest.approx(0.5)
    # asymmetric breadths use the larger one as the shared bound
    assert rc.position(0.2, 0.6, 0.6) == pytest.approx(0.0)
    assert rc.position(0.2, 0.6, 0.68) == pytest.approx(1.0)


def test_position_collapsed_interval_is_nan():
    assert np.isnan(rc.position(0.0, 0.0, 0.0))
    assert np.isnan(rc.position(1.0, 0.5, 1.0))


def test_median_difference_orders_classes():
    rows = [{"a": 0, "b": 1, "position": 0.1, "same": True},
            {"a": 2, "b": 3, "position": 0.2, "same": True},
            {"a": 4, "b": 5, "position": 0.8, "same": False},
            {"a": 6, "b": 7, "position": 0.9, "same": False}]
    assert rc.median_difference(rows) == pytest.approx(-0.7)


def test_median_difference_degenerate_is_nan():
    assert np.isnan(rc.median_difference([{"a": 0, "b": 1, "position": 0.1,
                                           "same": True}]))


def test_permutation_p_is_seeded_and_bounded():
    rng = np.random.default_rng(0)
    rows = [{"a": i, "b": i + 1, "position": float(rng.uniform()),
             "same": i % 2 == 0,
             "a_class": "x" if i % 2 == 0 else "y",
             "b_class": "x" if (i + 1) % 2 == 0 else "y"} for i in range(20)]
    obs = rc.median_difference(rows)
    a = rc.permutation_p(rows, obs, n_perm=50, seed=1)
    b = rc.permutation_p(rows, obs, n_perm=50, seed=1)
    assert a == b
    assert 0.0 < a[0] <= 1.0 and a[1] >= 0.0
