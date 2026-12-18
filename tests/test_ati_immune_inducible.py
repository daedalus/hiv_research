"""Tests for tools/ati_immune_inducible.py (pure functions, no data files)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import ati_immune_inducible as ai  # noqa: E402
from src import reservoir_model as rm  # noqa: E402


def test_inducible_kill_is_saturable_and_monotone():
    assert ai.inducible_kill(0.0, 8.0) == 0.0
    assert ai.inducible_kill(ai.K_HALF, 8.0) == pytest.approx(4.0)
    assert ai.inducible_kill(1e12, 8.0) == pytest.approx(8.0, rel=1e-6)
    vals = [ai.inducible_kill(v, 8.0) for v in (1, 10, 100, 1e3, 1e4, 1e5)]
    assert all(b > a for a, b in zip(vals, vals[1:]))


def test_rhs_induced_reduces_to_the_model_at_s_zero():
    P = rm.Params()
    y = [1e6, 11.3, 0.011, 0.5]
    assert ai.rhs_induced(0.0, y, P, 0.0) == pytest.approx(rm.rhs(0.0, y, P))


def test_rhs_induced_kills_more_infected_cells_as_s_grows():
    P = rm.Params()
    y = [1e6, 11.3, 1.0, 1e4]          # V at the half-saturation
    slow = ai.rhs_induced(0.0, y, P, 1.0)[2]
    fast = ai.rhs_induced(0.0, y, P, 4.0)[2]
    assert fast < slow < ai.rhs_induced(0.0, y, P, 0.0)[2]


def test_crossing_and_crossed_by():
    t = np.array([0.0, 1.0, 2.0, 3.0])
    V = np.array([0.0, 5.0, 20.0, 5.0])
    assert ai.crossing(t, V, 10.0) == pytest.approx(2.0)
    assert np.isnan(ai.crossing(t, V, 100.0))
    assert ai.crossed_by(t, V, 10.0, 2.5)
    assert not ai.crossed_by(t, V, 10.0, 1.5)


def test_calibrate_interpolates_and_clamps():
    grid = (0.0, 1.0, 2.0)
    assert ai.calibrate(grid, [1.0, 3.0, 5.0], 2.0) == pytest.approx(0.5)
    assert ai.calibrate(grid, [1.0, 3.0, 5.0], 0.0) == pytest.approx(0.0)   # below
    assert ai.calibrate(grid, [1.0, 3.0, 5.0], 9.0) == pytest.approx(2.0)   # above
    assert ai.calibrate(grid, [1.0, np.nan, 5.0], 4.0) == pytest.approx(2.0)
    assert np.isnan(ai.calibrate(grid, [np.nan] * 3, 4.0))


def test_regression_ati_summary_uses_suppressed_draws():
    # run_draws initially ignored v_at_ati, so draws already above the
    # threshold dominated the median. Only draws suppressed at interruption
    # are comparable to ATI trials.
    rows = [{"s": 0.0, "draw": 1, "v_at_ati": 1200.0, "rebound_1000": 1.8,
             "crossed_140": True},
            {"s": 0.0, "draw": 2, "v_at_ati": 10.0, "rebound_1000": 30.0,
             "crossed_140": True},
            {"s": 0.0, "draw": 3, "v_at_ati": 20.0, "rebound_1000": 50.0,
             "crossed_140": True}]
    s = ai.summarise(rows, 0.0, 1000.0, 140.0)
    assert s["n"] == 2
    assert s["median_days"] == pytest.approx(40.0)
