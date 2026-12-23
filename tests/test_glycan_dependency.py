"""Network-free tests for the glycan-dependency mechanism tool in tools/."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import glycan_dependency as gd  # noqa: E402


# --- alignment mapping -------------------------------------------------------

def test_column_map_skips_gaps_and_dots():
    # columns 1,3,5 carry residues -> HXB2 positions 1,2,3
    assert gd.column_map("A-C.D") == {1: 1, 3: 2, 5: 3}


def test_profile_keeps_reference_positions_and_drops_gaps():
    col_to_gp = {1: 1, 3: 2, 5: 3}
    assert gd.profile("A-C.D", col_to_gp) == {1: "A", 2: "C", 3: "D"}
    assert gd.profile("A-X.D", col_to_gp) == {1: "A", 3: "D"}


# --- sequons -----------------------------------------------------------------

def test_has_sequon_needs_n_x_st_without_proline():
    assert gd.has_sequon({1: "N", 2: "A", 3: "S"}, 1)
    assert gd.has_sequon({1: "N", 2: "K", 3: "T"}, 1)
    assert not gd.has_sequon({1: "N", 2: "P", 3: "S"}, 1)
    assert not gd.has_sequon({1: "N", 2: "A", 3: "G"}, 1)
    assert not gd.has_sequon({1: "Q", 2: "A", 3: "S"}, 1)


def test_status_matrix_is_strains_by_sites():
    profiles = {"s0": {1: "N", 2: "A", 3: "T"},
                "s1": {1: "N", 2: "P", 3: "T"},
                "s2": {}}
    out = gd.status_matrix(profiles, ["s0", "s1", "s2"], [1])
    assert out.tolist() == [[True], [False], [False]]


# --- paired contrasts --------------------------------------------------------

def test_dependence_is_the_paired_rate_difference():
    # two N332+ strains hit, two N332- missed -> +1
    hit = np.array([1, 1, 0, 0], bool)
    measured = np.ones(4, bool)
    status = np.array([True, True, False, False])
    assert gd.dependence(hit, measured, status) == pytest.approx(1.0)


def test_dependence_is_nan_without_both_groups():
    assert np.isnan(gd.dependence(np.array([1, 0]), np.ones(2, bool),
                                  np.array([True, True])))


def test_per_bnab_diff_keeps_only_bnabs_measured_on_both_sides():
    from src.bnab_coverage import Panel  # noqa: F401  (path is set up above)
    hit = np.array([[1, 1, 0, 1], [1, 0, 0, 0]], bool)
    measured = np.array([[1, 1, 1, 1], [1, 0, 1, 0]], bool)
    diffs = gd.per_bnab_diff(hit, measured, ["b0", "b1"],
                             np.array([2, 3]), np.array([0, 1]), min_abs=2)
    # b0: C 0.5 - B 1.0; b1: B 1/1 only -> dropped
    assert diffs == {"b0": pytest.approx(-0.5)}


def test_corr_perm_p_is_reproducible_and_floors_on_a_perfect_rank():
    x = np.arange(8, dtype=float)
    y = x ** 3
    first = gd.corr_perm_p(x, y, n_perm=50, seed=1)
    second = gd.corr_perm_p(x, y, n_perm=50, seed=1)
    assert first == second
    rho, p = first
    assert rho == pytest.approx(1.0)
    assert p == pytest.approx(1 / 51)  # no permutation beats the identity


def test_corr_perm_p_needs_a_seeded_rng_for_ties():
    rng = np.random.default_rng(0)
    x, y = rng.normal(size=20), rng.normal(size=20)
    assert gd.corr_perm_p(x, y, n_perm=100, seed=7) == \
        gd.corr_perm_p(x, y, n_perm=100, seed=7)


def test_has_sequon_rejects_an_unknown_middle_residue():
    # a gap at X is missing data, never "not proline"
    assert not gd.has_sequon({1: "N", 3: "T"}, 1)
