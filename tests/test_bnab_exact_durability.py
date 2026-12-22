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

from bnab_exact_durability import durability_milp  # noqa: E402
from src import bnab_coverage as bc  # noqa: E402


def _brute_best(panel, k):
    """(resilient count, combo) by enumerating every k-subset."""
    hit = panel.ic50 < bc.THRESHOLD
    cls = np.array(panel.classes)
    best = (-1, None)
    for combo in itertools.combinations(range(len(panel.bnabs)), k):
        res = sum(1 for s in range(hit.shape[1])
                  if hit[list(combo), s].any()
                  and len({cls[i] for i in combo if hit[i, s]}) >= 2)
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


def test_k_out_of_range_raises():
    panel = bc.synth_panel(seed=5, n_strains=6)
    for k in (0, len(panel.bnabs) + 1):
        with pytest.raises(ValueError):
            durability_milp(panel, k)


def test_milp_is_monotone_in_k():
    # adding a bnAb can never reduce resilience: the exact optima are
    # nondecreasing in k
    panel = bc.synth_panel(seed=7, n_strains=8)
    values = [durability_milp(panel, k, time_limit=120)["resilient"]
              for k in (1, 2, 3)]
    assert values == sorted(values)
