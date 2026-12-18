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


# ------------------------------------- profile classes, exact covers, orbits
def _profile_ids(panel):
    """Class index per bnAb from profile_classes (for canonical forms)."""
    ids = {}
    for c, members in enumerate(bc.profile_classes(panel)):
        for i in members:
            ids[i] = c
    return ids


def test_profile_classes_groups_identical_rows():
    panel = _toy_panel()
    assert bc.profile_classes(panel) == [[0, 1], [2], [3]]


def test_minimal_covers_toy_panel():
    panel = _toy_panel()
    covers = bc.minimal_covers(panel)
    # s0 is hit by A1,A2,B1; s1 by A1,A2; s2/s3 by B1,B2
    assert {frozenset(c) for c in covers} == {
        frozenset({0, 2}), frozenset({0, 3}),
        frozenset({1, 2}), frozenset({1, 3})}
    assert bc.minimum_cover(panel) in covers


def test_minimal_covers_matches_brute_force():
    panel = bc.synth_panel(seed=5, n_strains=8)
    sub = bc.Panel(panel.bnabs[:6], panel.classes[:6], panel.strains,
                   panel.ic50[:6], panel.strain_epitopes)
    # drop strains no bnAb neutralises: they make covering impossible and the
    # equality test vacuous
    hit = sub.ic50 < bc.THRESHOLD
    keep = hit.any(axis=0)
    sub = bc.Panel(sub.bnabs, sub.classes,
                   [s for s, k in zip(sub.strains, keep) if k],
                   sub.ic50[:, keep], sub.strain_epitopes[keep])
    covers = bc.minimal_covers(sub)
    assert covers  # the filtered panel is coverable
    covering = [c for r in range(7)
                for c in itertools.combinations(range(6), r)
                if bc.evaluate_combo(sub, c)["coverage"] == 1.0]
    minimal = {frozenset(c) for c in covering
               if not any(set(u) < set(c) for u in covering)}
    assert {frozenset(c) for c in covers} == minimal


def test_minimal_covers_empty_when_a_strain_escapes_everything():
    ic50 = np.array([[0.1, 50.0], [50.0, 50.0]])
    panel = bc.Panel(["A", "B"], ["X", "Y"], ["s0", "s1"], ic50,
                     np.zeros((2, 2), bool))
    assert bc.minimal_covers(panel) == []
    assert bc.minimum_cover(panel) is None


def test_exact_coverage_matches_direct_count():
    panel = bc.synth_panel(seed=2, n_strains=10)
    rng = np.random.default_rng(0)
    w = rng.random(len(panel.strains))
    for k in (1, 2, 3):
        for combo in itertools.combinations(range(6), k):
            assert bc.exact_coverage(panel, combo) == pytest.approx(
                bc.evaluate_combo(panel, combo)["coverage"])
            hit = (panel.ic50[list(combo)] < bc.THRESHOLD).any(axis=0)
            assert bc.exact_coverage(panel, combo, weights=w) == pytest.approx(
                float(w[hit].sum() / w.sum()))


def test_exact_coverage_groups_interchangeable_bnabs():
    panel = _toy_panel()
    # combo (0, 1) has two identical profiles: one class of size 2
    assert bc.exact_coverage(panel, [0, 1]) == pytest.approx(
        bc.evaluate_combo(panel, [0, 1])["coverage"])
    # ordered classes keep the inclusion-exclusion signs right
    assert bc.exact_coverage(panel, [0, 2]) == pytest.approx(
        bc.evaluate_combo(panel, [0, 2])["coverage"])
    with pytest.raises(ValueError):
        bc.exact_coverage(panel, [0], weights=[1.0, 1.0])


def test_cocktail_orbits_matches_brute_force():
    panel = _toy_panel()
    ids = _profile_ids(panel)
    for k in range(5):
        orbits = {tuple(sorted(ids[i] for i in combo))
                  for combo in itertools.combinations(range(len(panel.bnabs)), k)}
        assert bc.cocktail_orbits(panel, k) == len(orbits)
    # identical bnAbs collapse the space of essentially different cocktails
    assert bc.cocktail_orbits(panel, 2) < len(list(
        itertools.combinations(range(len(panel.bnabs)), 2)))
