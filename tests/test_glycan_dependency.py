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


# --- anchor prediction model ------------------------------------------------

def test_anchor_rates_needs_both_sides():
    # 10 strains, 5 per side: 3/5 hits on N332+, 2/5 on N332-
    hit = np.array([1, 1, 1, 0, 0, 0, 0, 0, 1, 1], bool)
    measured = np.ones(10, bool)
    status = np.array([True] * 5 + [False] * 5)
    assert gd.anchor_rates(hit, measured, np.arange(10), status) == (0.6, 0.4)
    # no N332- strain measured: the model cannot be fitted for this bnAb
    assert gd.anchor_rates(hit, measured, np.arange(10),
                           np.array([True] * 10)) is None


def test_predict_coverage_is_the_anchor_mixture():
    assert gd.predict_coverage(1.0, 0.0, 0.25) == pytest.approx(0.25)
    assert gd.predict_coverage(0.2, 0.6, 0.5) == pytest.approx(0.4)


def test_prediction_rows_scores_a_family_from_the_b_fit():
    # one bnAb, 12 strains: B 0-9 (5 N332+, 5 N332-), C 10-11
    hit = np.array([[1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0]], bool)
    measured = np.ones((1, 12), bool)
    status = np.array([True] * 5 + [False] * 5 + [True, False])
    cols = {"B": np.arange(10), "C": np.arange(10, 12)}
    rows = gd.prediction_rows(hit, measured, ["b0"], [0], cols, status,
                              {"C": 0.5}, min_family=2)
    assert len(rows) == 1
    # B fit: N332+ 0.6, N332- 0.0 -> C predicted .3; observed .5; baseline .3
    assert rows[0]["predicted"] == pytest.approx(0.3)
    assert rows[0]["observed"] == pytest.approx(0.5)
    assert rows[0]["baseline"] == pytest.approx(0.3)


def test_prediction_rows_skips_thin_families():
    hit = np.array([[1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0]], bool)
    measured = np.ones((1, 12), bool)
    status = np.array([True] * 5 + [False] * 5 + [True, False])
    cols = {"B": np.arange(10), "C": np.arange(10, 12)}
    assert gd.prediction_rows(hit, measured, ["b0"], [0], cols, status,
                              {"C": 0.5}, min_family=20) == []


def test_prediction_scores_reports_mae_against_the_baseline():
    rows = [{"observed": 1.0, "predicted": 1.0, "baseline": 0.5},
            {"observed": 0.0, "predicted": 0.0, "baseline": 0.5}]
    out = gd.prediction_scores(rows)
    assert out["n_cells"] == 2
    assert out["mae_model"] == pytest.approx(0.0)
    assert out["mae_baseline"] == pytest.approx(0.5)
    assert out["pearson"] == pytest.approx(1.0)


def test_prediction_scores_empty_is_nan():
    out = gd.prediction_scores([])
    assert out["n_cells"] == 0 and np.isnan(out["mae_model"])


def test_residual_rows_split_the_subtype_gap_by_anchor_status():
    # one bnAb, 8 strains: B 0-3, 01_AE 4-7; N332 at 0,1,4,5
    hit = np.array([[1, 1, 0, 0, 1, 0, 1, 0]], bool)
    measured = np.ones((1, 8), bool)
    status = np.array([True, True, False, False, True, True, False, False])
    rows = gd.residual_rows(hit, measured, [0], np.arange(4, 8), np.arange(4),
                            status, min_abs=1)
    by = {r["stratum"]: r["mean"] for r in rows}
    # N332+: B 1.0 vs AE 0.5 -> -0.5 ; N332-: B 0.0 vs AE 0.5 -> +0.5
    assert by["N332+"] == pytest.approx(-0.5)
    assert by["N332-"] == pytest.approx(0.5)


# --- bootstrap ---------------------------------------------------------------

def test_regression_bootstrap_reseeds_would_collapse_the_interval():
    # a fresh default_rng(seed) inside the resample loop draws the same
    # resample every time and the percentile interval has zero width
    lo, hi = gd.bootstrap_ci(np.array([0.0, 1.0, 2.0, 3.0]), n_boot=500, seed=0)
    assert hi > lo


def test_bootstrap_ci_is_reproducible_with_a_seed():
    values = np.arange(10, dtype=float)
    assert gd.bootstrap_ci(values, n_boot=200, seed=3) == \
        gd.bootstrap_ci(values, n_boot=200, seed=3)


def test_bootstrap_ci_brackets_the_mean():
    values = np.array([0.0, 1.0, 2.0, 3.0])
    lo, hi = gd.bootstrap_ci(values, n_boot=500, seed=0)
    assert lo <= values.mean() <= hi


def test_bootstrap_ci_of_a_constant_is_degenerate():
    assert gd.bootstrap_ci(np.full(5, 2.5), n_boot=50, seed=0) == (2.5, 2.5)
