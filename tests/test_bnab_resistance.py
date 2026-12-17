"""Resistance-weighted coverage for Track 3 (src/bnab_coverage.py).

The panel says which strains a bnAb neutralises; resistance says which
fraction of circulating strains would nevertheless escape it. Two joint
assumptions bracket the answer: independent resistance (optimistic) and fully
shared resistance (pessimistic, the worst case).
"""
from __future__ import annotations

import itertools

import numpy as np
import pytest

from src import bnab_coverage as bc


def _toy_panel():
    # 2 classes, 4 strains, 4 bnAbs; same panel as the Track 3 unit tests.
    ic50 = np.array([
        [0.1, 0.1, 50, 50],   # A1 (class X) covers s0, s1
        [0.1, 0.1, 50, 50],   # A2 (class X)
        [0.1, 50, 0.1, 0.1],  # B1 (class Y) covers s0, s2, s3
        [50, 50, 0.1, 0.1],   # B2 (class Y)
    ])
    return bc.Panel(["A1", "A2", "B1", "B2"], ["X", "X", "Y", "Y"],
                    [f"s{i}" for i in range(4)], ic50,
                    np.zeros((4, 2), bool))


def _zeros(n):
    return [0.0] * n


def test_zero_resistance_reproduces_evaluate_combo():
    # Control against itself: with no resistance the bounds must equal the
    # existing coverage exactly, for every combo of a random panel.
    panel = bc.synth_panel(seed=3, n_strains=12)
    for k in range(0, 3):
        for combo in itertools.combinations(range(len(panel.bnabs)), k):
            ref = bc.evaluate_combo(panel, combo)["coverage"]
            out = bc.resistance_bounds(panel, combo, _zeros(len(panel.bnabs)))
            assert abs(out["coverage_sensitive"] - ref) < 1e-12
            assert abs(out["coverage_optimistic"] - ref) < 1e-12
            assert abs(out["coverage_pessimistic"] - ref) < 1e-12


def test_single_bnab_scales_by_one_minus_resistance():
    # A1 covers s0, s1 of 4 strains (coverage 0.5); with 40% resistance the
    # expected covered fraction is 0.6 * 0.5 = 0.3 (both bounds coincide).
    out = bc.resistance_bounds(_toy_panel(), (0,), [0.4, 0.0, 0.0, 0.0])
    assert abs(out["coverage_sensitive"] - 0.5) < 1e-12
    assert abs(out["coverage_optimistic"] - 0.3) < 1e-12
    assert abs(out["coverage_pessimistic"] - 0.3) < 1e-12


def test_full_resistance_leaves_nothing():
    out = bc.resistance_bounds(_toy_panel(), (0, 2), [1.0, 1.0, 1.0, 1.0])
    assert out["coverage_optimistic"] == 0.0
    assert out["coverage_pessimistic"] == 0.0


def test_bounds_bracket_and_differ_on_shared_strain():
    # combo A1+B1 with 50% resistance each: strain s0 is neutralised by both,
    # so optimistic = 1-0.5*0.5 = 0.75, pessimistic = 1-0.5 = 0.5 there; the
    # other three strains are held by one bnAb (0.5). Means: 0.5625 / 0.5.
    out = bc.resistance_bounds(_toy_panel(), (0, 2), [0.5, 0.5, 0.5, 0.5])
    assert abs(out["coverage_optimistic"] - 0.5625) < 1e-12
    assert abs(out["coverage_pessimistic"] - 0.5) < 1e-12
    assert out["coverage_pessimistic"] < out["coverage_optimistic"]


def test_bounds_ordered_on_random_panels():
    rng = np.random.default_rng(11)
    panel = bc.synth_panel(seed=5, n_strains=20)
    for k in (1, 2, 3):
        for combo in itertools.combinations(range(len(panel.bnabs)), k):
            f = rng.uniform(0, 1, size=len(panel.bnabs))
            out = bc.resistance_bounds(panel, combo, f)
            assert out["coverage_pessimistic"] <= out["coverage_optimistic"] + 1e-12


def test_optimistic_monotone_in_resistance():
    # More resistance can never increase coverage.
    panel = _toy_panel()
    f = np.array([0.2, 0.3, 0.4, 0.5])
    base = bc.resistance_bounds(panel, (0, 2), f)
    for i in range(len(f)):
        g = f.copy()
        g[i] = min(f[i] + 0.2, 1.0)
        more = bc.resistance_bounds(panel, (0, 2), g)
        assert more["coverage_optimistic"] <= base["coverage_optimistic"] + 1e-12
        assert more["coverage_pessimistic"] <= base["coverage_pessimistic"] + 1e-12


def test_uniform_weights_equal_unweighted():
    panel = _toy_panel()
    f = [0.1, 0.2, 0.3, 0.4]
    a = bc.resistance_bounds(panel, (1, 2), f)
    b = bc.resistance_bounds(panel, (1, 2), f, weights=np.ones(4))
    assert a == b


def test_weights_shift_coverage():
    # A1 covers s0, s1; weighting s0 by 3 changes 2/4 to (3+1)/6.
    out = bc.resistance_bounds(_toy_panel(), (0,), _zeros(4),
                               weights=[3.0, 1.0, 1.0, 1.0])
    assert abs(out["coverage_sensitive"] - 4.0 / 6.0) < 1e-12


def test_empty_combo_is_zero():
    out = bc.resistance_bounds(_toy_panel(), (), _zeros(4))
    assert out["coverage_sensitive"] == 0.0
    assert out["coverage_optimistic"] == 0.0
    assert out["coverage_pessimistic"] == 0.0


@pytest.mark.parametrize("bad", [
    dict(resistance=[0.1, 0.2]),                    # wrong length
    dict(resistance=[0.1, 0.2, -0.1, 0.3]),         # negative fraction
    dict(resistance=[0.1, 0.2, 1.5, 0.3]),          # fraction > 1
    dict(resistance=[0.0] * 4, weights=[1.0, -1.0, 1.0, 1.0]),  # negative weight
    dict(resistance=[0.0] * 4, weights=[0.0, 0.0, 0.0, 0.0]),   # zero weight
    dict(resistance=[0.0] * 4, weights=[1.0, 1.0]),             # wrong length
])
def test_invalid_inputs_raise(bad):
    with pytest.raises(ValueError):
        bc.resistance_bounds(_toy_panel(), (0, 1), **bad)
