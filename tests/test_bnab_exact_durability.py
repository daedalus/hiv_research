"""Exact k-bnAb durability optimisation (tools/bnab_exact_durability.py).

The MILP must agree with exhaustive enumeration wherever enumeration is
possible, and the class rows must be inequalities: an equality formulation
forces y_s = 2 on strains hit by three classes and reports a too-low optimum.
"""
from __future__ import annotations

import itertools
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))

from bnab_exact_durability import (durability_milp, restrict_consistent,  # noqa: E402
                                   with_coarse_classes)
from src import bnab_coverage as bc  # noqa: E402


def _brute_best(panel, k, min_classes=2):
    """(resilient count, combo) by enumerating every k-subset."""
    hit = panel.ic50 < bc.THRESHOLD
    cls = np.array(panel.classes)
    best = (-1, None)
    for combo in itertools.combinations(range(len(panel.bnabs)), k):
        res = sum(1 for s in range(hit.shape[1])
                  if len({cls[i] for i in combo if hit[i, s]}) >= min_classes)
        if res > best[0]:
            best = (res, combo)
    return best


@pytest.mark.parametrize("seed", [3, 11, 19])
@pytest.mark.parametrize("k", [1, 2, 3, 4])
def test_milp_matches_brute_force(seed, k):
    panel = bc.synth_panel(seed=seed, n_strains=10)
    value, _ = _brute_best(panel, k)
    r = durability_milp(panel, k, time_limit=120)
    assert r["optimal"]
    assert r["resilient"] == value
    assert r["durability"] == pytest.approx(value / len(panel.strains))
    assert r["bound"] == pytest.approx(value, abs=1e-6)


def test_regression_class_rows_are_inequalities():
    # A strain hit by three classes: the equality formulation forces
    # y_s = sum w - w_c = 2 for every class and is infeasible under y <= 1,
    # which pushed the solver to a different (worse) combo. Here every 3-set
    # of three classes on one strain is resilient and the optimum is 1.
    ic50 = np.array([[0.1], [0.1], [0.1], [50.0]])
    panel = bc.Panel(["A", "B", "C", "D"], ["X", "Y", "Z", "X"], ["s0"],
                     ic50, np.zeros((1, 3), bool))
    r = durability_milp(panel, 3, time_limit=60)
    assert r["optimal"] and r["resilient"] == 1
    assert len(r["picks"]) == 3


def test_regression_unhit_strain_is_not_resilient():
    # s1 is neutralised by nobody: without the base row y_s1 floats free and
    # the optimum counts it. 2 bnAbs of different classes cover only s0.
    ic50 = np.array([[0.1, 50.0], [0.1, 50.0]])
    panel = bc.Panel(["A", "B"], ["X", "Y"], ["s0", "s1"], ic50,
                     np.zeros((2, 2), bool))
    r = durability_milp(panel, 2, time_limit=60)
    assert r["optimal"] and r["resilient"] == 1
    assert r["durability"] == pytest.approx(0.5)


def test_regression_direct_score_uses_the_given_threshold():
    # IC50 = 5 between the cutoffs: resilient at 10, not even hit at 1. The
    # first version re-scored the incumbent at the default threshold, so a
    # --threshold run reported a count that contradicted its own bound.
    ic50 = np.array([[5.0], [5.0]])
    panel = bc.Panel(["A", "B"], ["X", "Y"], ["s0"], ic50,
                     np.zeros((1, 2), bool))
    at10 = durability_milp(panel, 2, time_limit=60, thresh=10.0)
    at1 = durability_milp(panel, 2, time_limit=60, thresh=1.0)
    assert at10["resilient"] == 1 and at10["bound"] == pytest.approx(1.0)
    assert at1["resilient"] == 0 and at1["bound"] == pytest.approx(0.0)


@pytest.mark.parametrize("seed", [3, 19])
@pytest.mark.parametrize("k", [3, 4])
def test_multiclass_milp_matches_brute_force(seed, k):
    # m = 3 uses the class-selection formulation; it must agree with
    # exhaustive enumeration like the pairwise one
    panel = bc.synth_panel(seed=seed, n_strains=10)
    value, _ = _brute_best(panel, k, min_classes=3)
    r = durability_milp(panel, k, time_limit=120, min_classes=3)
    assert r["optimal"]
    assert r["resilient"] == value


def test_multiclass_two_equals_the_documented_metric():
    # m = 2 must reproduce evaluate_combo's durability exactly
    panel = bc.synth_panel(seed=5, n_strains=9)
    for k in (2, 3):
        r = durability_milp(panel, k, time_limit=120, min_classes=2)
        best = max(bc.evaluate_combo(panel, c)["durability_score"]
                   for c in itertools.combinations(range(len(panel.bnabs)), k))
        assert r["durability"] == pytest.approx(best)


def test_class_cap_limits_members_per_class():
    # A1, A2 are both class X and together give only one class on s1; with
    # class_cap=1 a 2-set must be cross-class (X + Y), which is what the
    # m=2 resilience requires anyway, so the optimum is unchanged; with
    # class_cap=1 on a 3-set the tool never picks two members of one class.
    ic50 = np.array([[0.1, 0.1], [0.1, 0.1], [0.1, 0.1]])
    panel = bc.Panel(["A1", "A2", "B1"], ["X", "X", "Y"], ["s0", "s1"],
                     ic50, np.zeros((2, 2), bool))
    r = durability_milp(panel, 2, time_limit=60, class_cap=1)
    assert r["optimal"] and r["resilient"] == 2
    assert {panel.classes[i] for i in r["picks"]} == {"X", "Y"}
    # class_cap=1 with only one class and k=2 is infeasible (no incumbent)
    only_x = bc.Panel(["A1", "A2"], ["X", "X"], ["s0"], ic50[:2, :1],
                      np.zeros((1, 2), bool))
    r2 = durability_milp(only_x, 2, time_limit=60, class_cap=1)
    assert r2["picks"] == ()


def test_k_out_of_range_raises():
    panel = bc.synth_panel(seed=5, n_strains=6)
    for k in (0, len(panel.bnabs) + 1):
        with pytest.raises(ValueError):
            durability_milp(panel, k)


def test_packing_lower_bound_is_valid_and_tight_on_toy():
    from fractions import Fraction

    from bnab_exact_durability import (m_fold_lower_bounds,
                                       packing_lower_bound)

    # A hits s0, s1; B hits s0 only. Max packing: alpha = (1, 0) -> V = 1.
    ic50 = np.array([[0.1, 0.1], [0.1, 50.0]])
    panel = bc.Panel(["A", "B"], ["X", "Y"], ["s0", "s1"], ic50,
                     np.zeros((2, 2), bool))
    v = packing_lower_bound(panel)
    assert v == Fraction(1)
    bounds = m_fold_lower_bounds(v, 3)
    assert bounds == {1: 1, 2: 2, 3: 3}
    # the exact brute-force minima agree: k=1 covers both strains; with k=2
    # only s0 has two classes (s1 has A alone), so 1 resilient strain
    assert _brute_best(panel, 1, min_classes=1)[0] == 2
    assert _brute_best(panel, 2)[0] == 1


@pytest.mark.parametrize("seed", [5, 7, 11, 13, 17])
def test_packing_lower_bound_never_exceeds_the_true_minimum(seed):
    from bnab_exact_durability import (m_fold_lower_bounds,
                                       packing_lower_bound)

    panel = bc.synth_panel(seed=seed, n_strains=8)
    v = packing_lower_bound(panel)
    if v is None:
        # some strain is hit by no bnAb: no cover of any order exists
        hit = panel.ic50 < bc.THRESHOLD
        assert not hit.any(axis=0).all()
        return
    bounds = m_fold_lower_bounds(v, 3)
    nb = len(panel.bnabs)
    for m, lb in bounds.items():
        best = next((k for k in range(1, nb + 1)
                     if _brute_best(panel, k, min_classes=m)[0]
                     == len(panel.strains)), None)
        if best is not None:
            assert lb <= best


def test_packing_lower_bound_on_real_ratio():
    from fractions import Fraction

    from bnab_exact_durability import m_fold_lower_bounds

    # V = 27/13 gives ceil(27m/13): 3, 5, 7, 9, 11 for m = 1..5
    v = Fraction(27, 13)
    assert m_fold_lower_bounds(v, 5) == {1: 3, 2: 5, 3: 7, 4: 9, 5: 11}


def test_milp_is_monotone_in_k():
    # adding a bnAb can never reduce resilience: the exact optima are
    # nondecreasing in k
    panel = bc.synth_panel(seed=7, n_strains=8)
    values = [durability_milp(panel, k, time_limit=120)["resilient"]
              for k in (1, 2, 3)]
    assert values == sorted(values)


def test_with_coarse_classes_merges_and_keeps_the_matrix():
    panel = bc.synth_panel(seed=3, n_strains=5)
    out = with_coarse_classes(panel)
    assert out.bnabs == panel.bnabs and out.strains == panel.strains
    assert np.array_equal(out.ic50, panel.ic50)
    assert len(set(out.classes)) <= len(set(panel.classes))
    # a label the coarse map cannot resolve becomes one shared bucket
    ic50 = np.array([[0.1], [0.1]])
    toy = bc.Panel(["A", "B"], [";", "non-HIV"], ["s0"], ic50,
                   np.zeros((1, 2), bool))
    assert with_coarse_classes(toy).classes == ["unknown", "unknown"]


def test_restrict_consistent_drops_infeasible_resistance():
    # narrow hits 1 of 3 strains but is resistant in 2/3: no joint can carry
    # that resistance on its one hit strain; broad hits all 3 and is kept
    ic50 = np.array([[0.1, 0.1, 0.1], [0.1, 50.0, 50.0]])
    panel = bc.Panel(["broad", "narrow"], ["X", "Y"], ["s0", "s1", "s2"],
                     ic50, np.zeros((3, 2), bool))
    out = restrict_consistent(panel)
    assert out.bnabs == ["broad"]
    assert np.array_equal(out.ic50, panel.ic50[[0]])


def test_restrict_consistent_keeps_exactly_the_feasible():
    from fractions import Fraction

    panel = bc.synth_panel(seed=11, n_strains=6)
    out = restrict_consistent(panel)
    hit = panel.ic50 < bc.THRESHOLD
    measured = np.isfinite(panel.ic50)

    def f_of(i):
        return Fraction(int((measured[i] & ~hit[i]).sum()), int(measured[i].sum()))

    kept, dropped = set(out.bnabs), set(panel.bnabs) - set(out.bnabs)
    assert kept and dropped          # the panel has both kinds
    for name in kept:
        i = panel.bnabs.index(name)
        assert f_of(i) <= Fraction(int(hit[i].sum()), len(panel.strains))
    for name in dropped:
        i = panel.bnabs.index(name)
        assert f_of(i) > Fraction(int(hit[i].sum()), len(panel.strains))
