"""PSLQ audit of the project's LP values (tools/pslq_project_audit.py).

The exact per-strain values are the ground truth: a PSLQ hit is only
"verified" when it equals them, and the large-denominator case must never be
reported as verified.
"""
from __future__ import annotations

import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))

from pslq_project_audit import (Recovery, classify, exact_pointwise,  # noqa: E402
                               recover)
from src import bnab_coverage as bc  # noqa: E402


def _toy_panel():
    ic50 = np.array([
        [0.1, 0.1, 50, 50],
        [0.1, 0.1, 50, 50],
        [0.1, 50, 0.1, 0.1],
        [50, 50, 0.1, 0.1],
    ])
    return bc.Panel(["A1", "A2", "B1", "B2"], ["X", "X", "Y", "Y"],
                    [f"s{i}" for i in range(4)], ic50,
                    np.zeros((4, 2), bool))


def test_exact_pointwise_matches_the_code():
    """Control against itself: the Fraction formula equals resistance_bounds."""
    panel = _toy_panel()
    combo = (0, 2)
    hit = panel.ic50 < bc.THRESHOLD
    measured = np.isfinite(panel.ic50)
    f = [float(Fraction(int((measured[i] & ~hit[i]).sum()),
                        int(measured[i].sum())))
         for i in range(len(panel.bnabs))]
    out = bc.resistance_bounds(panel, combo, f)
    exact = exact_pointwise(panel, combo)
    for key, value in exact.items():
        assert float(value) == pytest.approx(out[key], abs=1e-12)


def test_exact_pointwise_treats_missing_as_unmeasured():
    ic50 = np.array([[0.1, np.nan], [0.1, np.nan]])
    panel = bc.Panel(["A", "B"], ["X", "Y"], ["s0", "s1"], ic50,
                     np.zeros((2, 2), bool))
    exact = exact_pointwise(panel, (0, 1))
    # s0 both hit with f = 0, s1 nobody hits: optimistic 1/2, pessimistic 1/2
    assert exact["coverage_optimistic"] == Fraction(1, 2)
    assert exact["coverage_pessimistic"] == Fraction(1, 2)


def test_recover_finds_a_small_denominator():
    assert recover(float(Fraction(248, 253))) == (248, 253)
    assert classify((248, 253), Fraction(248, 253)) is Recovery.VERIFIED


def test_regression_large_denominator_hit_is_not_verified():
    # the per-strain exact value has denominator 62997 ~ 6e4 here (real panel
    # ~1e7): the float is compatible with many rationals, so any hit is a
    # different one and must classify as mismatch, never verified
    exact = Fraction(62720, 62997)
    got = recover(float(exact))
    assert classify(got, exact) is not Recovery.VERIFIED


def test_classify_states():
    assert classify(None, None) is Recovery.NONE
    assert classify((1, 2), None) is Recovery.CANDIDATE
    assert classify((2, 4), Fraction(1, 2)) is Recovery.VERIFIED
    assert classify((1, 3), Fraction(1, 2)) is Recovery.MISMATCH
