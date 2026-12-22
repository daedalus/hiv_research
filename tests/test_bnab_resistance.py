"""Resistance-weighted coverage for Track 3 (src/bnab_coverage.py).

The panel says which strains a bnAb neutralises; resistance says which
fraction of circulating strains would nevertheless escape it. Two joint
assumptions bracket the answer: independent resistance (optimistic) and fully
shared resistance (pessimistic, the worst case).
"""
from __future__ import annotations

import itertools
import sys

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
    # so worst case 1-0.5 = 0.5 and best case 1-0 = 1 there; the other three
    # strains are held by one bnAb (0.5). Means: pessimistic 0.5 / optimistic
    # 0.625; independence (1-0.25 on s0) is 0.5625, strictly inside.
    out = bc.resistance_bounds(_toy_panel(), (0, 2), [0.5, 0.5, 0.5, 0.5])
    assert abs(out["coverage_optimistic"] - 0.625) < 1e-12
    assert abs(out["coverage_pessimistic"] - 0.5) < 1e-12
    assert abs(out["coverage_independent"] - 0.5625) < 1e-12
    assert out["coverage_pessimistic"] < out["coverage_independent"]
    assert out["coverage_independent"] < out["coverage_optimistic"]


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


# ------------------------------------------------ sharp Frechet bounds
def _coupling_range(f, D):
    """Exhaustive min/max coverage over integer joints on all failure subsets.

    A joint is a count n_S (summing to D) for every failure subset S, with
    marginals sum_{S containing i} n_S = f_i * D. Coverage is 1 - n_full / D.
    """
    k = len(f)
    mr = [round(x * D) for x in f]
    assert all(abs(x * D - m) < 1e-9 for x, m in zip(f, mr)), "f must be a multiple of 1/D"
    subsets = list(range(1 << k))  # includes the empty failure set
    best = [1.0, 0.0]

    def rec(s, counts, left):
        if s == len(subsets):
            if left:
                return
            if any(sum(c for sub, c in zip(subsets, counts) if sub >> i & 1) != mr[i]
                   for i in range(k)):
                return
            cov = (D - counts[(1 << k) - 1]) / D
            best[0] = min(best[0], cov)
            best[1] = max(best[1], cov)
            return
        for c in range(left + 1):
            rec(s + 1, counts + [c], left - c)

    rec(0, [], D)
    return best


@pytest.mark.parametrize("f,D", [
    ([0.9, 0.3], 10), ([0.6, 0.6], 5), ([0.5, 0.5, 0.5], 4), ([0.8, 0.4], 5),
])
def test_sharp_bounds_match_exhaustive_couplings(f, D):
    # The theorem: attainable coverage is exactly
    # [1 - min f, 1 - max(0, sum f - k + 1)], checked against every joint.
    lo, hi = _coupling_range(f, D)
    assert lo == pytest.approx(1 - min(f))
    assert hi == pytest.approx(1 - max(0.0, sum(f) - len(f) + 1))


def test_regression_shared_resistance_bound_uses_min_not_max():
    # One strain neutralised by both bnAbs, f = (0.9, 0.3): fully shared /
    # nested resistance gives P(all fail) = min f = 0.3, so coverage >= 0.7.
    # The old formula 1 - max f = 0.1 was labelled the worst case but is
    # unattainable (P(all fail) <= min f).
    ic50 = np.array([[0.1], [0.1]])
    panel = bc.Panel(["A", "B"], ["X", "Y"], ["s0"], ic50, np.zeros((1, 2), bool))
    out = bc.resistance_bounds(panel, (0, 1), [0.9, 0.3])
    assert out["coverage_pessimistic"] == pytest.approx(0.7)
    assert out["coverage_optimistic"] == pytest.approx(0.8)
    assert out["coverage_independent"] == pytest.approx(0.73)
    assert 1 - max(0.9, 0.3) < out["coverage_pessimistic"] - 1e-12
    assert out["coverage_independent"] < out["coverage_optimistic"] - 1e-12


def test_nested_coupling_attains_pessimistic_on_every_strain():
    # A_i = {U < f_i} gives P(all hitters fail) = min f for all strains at once.
    panel = _toy_panel()
    f = np.array([0.9, 0.7, 0.3, 0.5])
    hit = panel.ic50[[0, 2]] < bc.THRESHOLD
    f_combo = f[[0, 2]]
    expected = float(np.mean(
        [(1 - min(f_combo[j] for j in range(2) if hit[j, s]))
         if hit[:, s].any() else 0.0
         for s in range(len(panel.strains))]))
    out = bc.resistance_bounds(panel, (0, 2), f)
    assert out["coverage_pessimistic"] == pytest.approx(expected)


def test_minimal_covers_max_size_caps_the_search():
    panel = bc.synth_panel(seed=5, n_strains=8)
    hit = panel.ic50 < bc.THRESHOLD
    keep = hit.any(axis=0)
    sub = bc.Panel(panel.bnabs, panel.classes,
                   [s for s, k in zip(panel.strains, keep) if k],
                   panel.ic50[:, keep], panel.strain_epitopes[keep])
    full = bc.minimal_covers(sub)
    capped = bc.minimal_covers(sub, max_size=2)
    assert capped == [c for c in full if len(c) <= 2]


def test_minimum_cocktails_reports_every_smallest_cover():
    if "tools" not in sys.path:
        sys.path.insert(0, "tools")
    from bnab_exact_covers import minimum_cocktails

    panel = _toy_panel()
    size, covers = minimum_cocktails(panel)
    assert size == 2
    assert {frozenset(c) for c in covers} == {
        frozenset(c) for c in bc.minimal_covers(panel)}


# ------------------------------------------ sharp mean bound (LP, not per strain)
def _brute_mean_range(hit_rows, f, D):
    """Min/max strain-weighted mean coverage over every integer joint, by hand.

    Two strains, per-strain mass D/2, cells (strain, failure subset of that
    strain's hitters). Only small D is feasible; the point is an oracle.
    """
    cells = []
    for s, hitters in enumerate(hit_rows):
        cells.extend((s, frozenset(c)) for r in range(len(hitters) + 1)
                     for c in itertools.combinations(hitters, r))
    mass = D // len(hit_rows)
    best = [1.0, 0.0]
    for counts in itertools.product(range(D + 1), repeat=len(cells)):
        if sum(counts) != D:
            continue
        if any(sum(c for (s, _), c in zip(cells, counts) if s == t) != mass
               for t in range(len(hit_rows))):
            continue
        if any(sum(c for (_, sub), c in zip(cells, counts) if i in sub)
               != round(f[i] * D) for i in range(len(f))):
            continue
        covered = sum(0.5 * (mass - c) / mass
                      for (s, sub), c in zip(cells, counts)
                      if sub == frozenset(hit_rows[s]))
        best[0] = min(best[0], covered)
        best[1] = max(best[1], covered)
    return best


def test_regression_per_strain_upper_is_not_jointly_sharp():
    # 2 bnAbs, 2 strains; bnAb B neutralises only s0, so with f=(0.5, 0.5) it
    # must fail always on s0 (q=1). Exhaustive joints give max coverage 0.5,
    # while resistance_bounds plugs q=f everywhere and reports 0.75.
    ic50 = np.array([[0.1, 0.1], [0.1, 50.0]])
    panel = bc.Panel(["A", "B"], ["X", "Y"], ["s0", "s1"], ic50,
                     np.zeros((2, 2), bool))
    f = [0.5, 0.5]
    out = bc.resistance_bounds(panel, (0, 1), f)
    assert out["coverage_optimistic"] == pytest.approx(0.75)

    lo, hi = _brute_mean_range([[0, 1], [0]], f, D=2)
    assert (lo, hi) == (pytest.approx(0.5), pytest.approx(0.5))
    assert out["coverage_sharp_optimistic"] == pytest.approx(hi)
    assert out["coverage_sharp_pessimistic"] == pytest.approx(lo)
    assert out["coverage_sharp_optimistic"] < out["coverage_optimistic"] - 1e-12


def test_regression_per_strain_pessimistic_is_not_a_floor():
    # A hits both strains, B only s0, f=(0.9, 0.3): B must fail on all of s0
    # (q=0.6) and A's conditional marginals must average 0.9. The nested joint
    # behind coverage_pessimistic (0.4) is not physical, and the true worst
    # case (0.2) is below even the per-strain optimistic value (0.45).
    ic50 = np.array([[0.1, 0.1], [0.1, 50.0]])
    panel = bc.Panel(["A", "B"], ["X", "Y"], ["s0", "s1"], ic50,
                     np.zeros((2, 2), bool))
    out = bc.resistance_bounds(panel, (0, 1), [0.9, 0.3])
    assert out["coverage_pessimistic"] == pytest.approx(0.4)
    assert out["coverage_optimistic"] == pytest.approx(0.45)
    assert out["coverage_sharp_pessimistic"] == pytest.approx(0.2)
    assert out["coverage_sharp_optimistic"] == pytest.approx(0.3)
    assert out["coverage_sharp_optimistic"] < out["coverage_pessimistic"] - 1e-12


def test_regression_no_hitter_strain_is_never_covered():
    # s1 is hit by no combo member: its all-fail probability is 1 (empty
    # hitter set), so the best mean coverage is 0.5 even at zero resistance.
    # The first LP version left z_s free and reported 1.0.
    ic50 = np.array([[0.1, 50.0]])
    panel = bc.Panel(["A"], ["X"], ["s0", "s1"], ic50, np.zeros((2, 1), bool))
    out = bc.resistance_bounds(panel, (0,), [0.0])
    assert out["coverage_sensitive"] == pytest.approx(0.5)
    assert out["coverage_sharp_optimistic"] == pytest.approx(0.5)
    assert out["coverage_sharp_pessimistic"] == pytest.approx(0.5)


def test_sharp_single_strain_equals_per_strain():
    # With one strain the marginals pin q = f, so the LP bracket is the
    # pointwise Frechet bracket exactly.
    ic50 = np.array([[0.1], [0.1]])
    panel = bc.Panel(["A", "B"], ["X", "Y"], ["s0"], ic50,
                     np.zeros((1, 2), bool))
    out = bc.resistance_bounds(panel, (0, 1), [0.9, 0.3])
    assert out["coverage_sharp_optimistic"] == pytest.approx(0.8)
    assert out["coverage_sharp_pessimistic"] == pytest.approx(0.7)


def test_sharp_mean_matches_exhaustive_joints():
    # The LP is a relaxation of the integer joint space: it always brackets it
    # (max >=, min <=), and both ends are exact when the optimum is integral.
    rng = np.random.default_rng(4)
    for D in (4, 8):
        for _ in range(6):
            ic50 = rng.choice([0.1, 50.0], size=(2, 2))
            panel = bc.Panel(["A", "B"], ["X", "Y"], ["s0", "s1"], ic50,
                             np.zeros((2, 2), bool))
            f = rng.integers(0, D + 1, size=2) / D
            out = bc.resistance_bounds(panel, (0, 1), f)
            if not out["sharp_feasible"]:
                continue
            hit_rows = [[i for i in range(2) if panel.ic50[i, s] < bc.THRESHOLD]
                        for s in range(2)]
            lo, hi = _brute_mean_range(hit_rows, f, D)
            assert out["coverage_sharp_optimistic"] >= hi - 1e-9
            assert out["coverage_sharp_pessimistic"] <= lo + 1e-9
            assert out["coverage_sharp_pessimistic"] <= \
                out["coverage_sharp_optimistic"] + 1e-12


def test_lp_infeasible_when_resistance_exceeds_neutralised_fraction():
    # one bnAb neutralising s0 only: it cannot be resistant in 90% of strains
    ic50 = np.array([[0.1, 50.0]])
    panel = bc.Panel(["A"], ["X"], ["s0", "s1"], ic50, np.zeros((2, 1), bool))
    best, worst, feasible = bc.sharp_mean_coverage(panel, (0,), [0.9])
    assert not feasible
    assert np.isnan(best) and np.isnan(worst)
    out = bc.resistance_bounds(panel, (0,), [0.9])
    assert not out["sharp_feasible"]


def test_exact_worst_case_matches_joint_oracle_and_lp():
    from fractions import Fraction
    if "tools" not in sys.path:
        sys.path.insert(0, "tools")
    from bnab_resistance_lp import exact_worst_case

    ic50 = np.array([[0.1, 0.1], [0.1, 50.0]])
    panel = bc.Panel(["A", "B"], ["X", "Y"], ["s0", "s1"], ic50,
                     np.zeros((2, 2), bool))
    f = [0.5, 0.5]
    lo, _ = _brute_mean_range([[0, 1], [0]], f, D=2)
    exact = exact_worst_case(panel, (0, 1), f)
    out = bc.resistance_bounds(panel, (0, 1), f)
    assert exact == lo == Fraction(1, 2)
    assert exact == pytest.approx(out["coverage_sharp_pessimistic"])


def test_regression_exact_worst_case_zero_resistance_coordinate():
    # f = (0, 0): the dual minimiser is lam = (1, 1), where d.lam can exceed 1.
    # Restricting the search to d.lam <= 1 or dropping zero-f coordinates
    # returned 2/3 instead of the exact 1.
    from fractions import Fraction
    if "tools" not in sys.path:
        sys.path.insert(0, "tools")
    from bnab_resistance_lp import exact_worst_case

    ic50 = np.array([[0.1, 50.0, 0.1], [0.1, 0.1, 50.0]])
    panel = bc.Panel(["A", "B"], ["X", "Y"], ["s0", "s1", "s2"], ic50,
                     np.zeros((3, 2), bool))
    assert exact_worst_case(panel, (0, 1), [0.0, 0.0]) == Fraction(1)


def test_exact_worst_case_infeasible_and_empty():
    from fractions import Fraction
    if "tools" not in sys.path:
        sys.path.insert(0, "tools")
    from bnab_resistance_lp import exact_worst_case

    ic50 = np.array([[0.1, 50.0]])
    panel = bc.Panel(["A"], ["X"], ["s0", "s1"], ic50, np.zeros((2, 1), bool))
    assert exact_worst_case(panel, (0,), [0.9]) is None
    assert exact_worst_case(panel, (), [0.9]) == Fraction(0)
