"""Network-free tests for the real-panel combination ranking in tools/."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import bnab_real_ranking as rk  # noqa: E402
from src import bnab_coverage as bc  # noqa: E402


def _panel():
    # 5 bnAbs x 6 strains; 0,1,2,4 are measured everywhere, 3 only on s0,s1
    ic50 = np.array([
        [0.1, 0.1, 0.1, 50, 50, 50],
        [0.1, 0.1, 50, 0.1, 50, 50],
        [0.1, 50, 50, 0.1, 0.1, 50],
        [0.1, 0.1, np.nan, np.nan, np.nan, np.nan],
        [50, 50, 0.1, 0.1, 0.1, 0.1],
    ])
    return bc.Panel([f"A{i}" for i in range(5)],
                    ["gp120 CD4bs", "gp120 V3 // V3 glycan (V3g)",
                     "gp41 MPER (membrane proximal external region)",
                     "gp120 CD4bs", "gp120 V2 // V2 glycan(V2g) // V2 apex"],
                    [f"s{i}" for i in range(6)], ic50, np.zeros((6, 3), bool))


def test_common_panel_finds_the_largest_fully_measured_block():
    sub = rk.common_panel(_panel(), min_common=2)
    assert sub.bnabs == ["A0", "A1", "A2", "A4"]
    assert sub.strains == [f"s{i}" for i in range(6)]
    assert np.isfinite(sub.ic50).all()


def test_triple_metrics_match_evaluate_combo():
    panel = _panel()
    triples, metrics = rk.triple_metrics(panel)
    for t, (coverage, resilience, durability) in zip(triples, metrics):
        ref = bc.evaluate_combo(panel, tuple(t))
        assert coverage == pytest.approx(ref["coverage"])
        assert resilience == pytest.approx(ref["escape_resilience"])
        assert durability == pytest.approx(ref["durability_score"])


def test_bootstrap_ci_is_seeded_and_inside_unit_interval():
    panel = _panel()
    a = rk.bootstrap_ci(panel, (0, 1), n_boot=50, seed=0)
    b = rk.bootstrap_ci(panel, (0, 1), n_boot=50, seed=0)
    assert a == b
    assert 0.0 <= a[0] <= a[1] <= 1.0


def test_regression_missing_ic50_is_not_resistance():
    # A3 is measured on s0, s1 only (both sensitive). The old inline
    # 1 - mean(ic50 < THRESHOLD) counted the four NaN cells as resistant
    # (0.667); missing cells must not enter the resistance fraction.
    resistance = rk.resistance_fractions(_panel())
    assert resistance[3] == pytest.approx(0.0)
    # fully measured bnAbs are the plain resistant fraction
    assert resistance[0] == pytest.approx(3 / 6)
    assert resistance[4] == pytest.approx(2 / 6)
