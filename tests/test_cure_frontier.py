"""Network-free tests for the cure-frontier tool in tools/."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import cure_frontier as cf  # noqa: E402


def test_grid_points_is_the_product():
    pts = cf.grid_points({"a": (1, 2), "b": (3, 4, 5)})
    assert len(pts) == 6
    assert pts[0] == {"a": 1, "b": 3}
    assert {"a": 2, "b": 5} in pts


def test_group_spread_zero_for_identical_values():
    rows = [{"lambda": 0.01, "log10_p": -2.0}, {"lambda": 0.01, "log10_p": -2.0}]
    assert cf.group_spread(rows) == {0.01: 0.0}


def test_group_spread_reports_the_worst_member():
    rows = [{"lambda": 0.01, "log10_p": -2.0}, {"lambda": 0.01, "log10_p": -5.0},
            {"lambda": 0.02, "log10_p": 0.0}]
    spreads = cf.group_spread(rows)
    assert spreads[0.01] == pytest.approx(3.0)
    assert spreads[0.02] == 0.0


def test_summarise_separates_global_from_near_frontier():
    # the same lambda has a huge spread far from the frontier and none near it
    rows = [{"lambda": 0.0015, "log10_p": -100.0},
            {"lambda": 0.0015, "log10_p": -104.0},
            {"lambda": 0.0163, "log10_p": -0.30},
            {"lambda": 0.0163, "log10_p": -0.305}]
    s = cf.summarise(rows, threshold=0.0163, near=0.002, tol=0.01)
    assert s["claim_A_holds"] is False
    assert s["claim_B_holds"] is True
    assert s["n_points"] == 4


def test_frontier_rows_are_deterministic_and_near_equivalent():
    from src import reservoir_model as rm
    y0 = (1.0e6, 2.0, 0.0, 0.0)
    # equal lambda: edit 0.011 vs lra 0.011 (both give 0.0125/day with r=1e-3)
    pts = [{"edit": 0.011, "lra": 0.0, "lock": 0.0, "kill_boost": 0.0},
           {"edit": 0.0, "lra": 0.011, "lock": 0.0, "kill_boost": 0.0}]
    first = cf.frontier_rows(pts, y0, days=30.0, volume=1.0)
    again = cf.frontier_rows(pts, y0, days=30.0, volume=1.0)
    assert first == again
    assert first[0]["lambda"] == pytest.approx(first[1]["lambda"])
    assert first[0]["log10_p"] == pytest.approx(first[1]["log10_p"], abs=0.05)
