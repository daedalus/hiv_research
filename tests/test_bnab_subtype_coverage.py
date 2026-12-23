"""Network-free tests for the subtype-resolved CATNAP coverage tool in tools/."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import bnab_subtype_coverage as bsc  # noqa: E402

# three bnAbs x five strains: B B C C C
HIT = np.array([
    [1, 1, 0, 0, 1],
    [0, 1, 1, 0, 0],
    [1, 0, 0, 0, 1],
], dtype=bool)
MEASURED = np.array([
    [1, 1, 1, 1, 0],
    [1, 1, 1, 1, 1],
    [0, 1, 1, 0, 1],
], dtype=bool)
SUBTYPES = np.array(["B", "B", "C", "C", "C"])
COLS_B = np.array([0, 1])
COLS_C = np.array([2, 3, 4])


# --- paired_diff -------------------------------------------------------------

def test_paired_diff_uses_only_bnabs_measured_on_both_sides():
    # bnAb 0: B 1.0, C 0.0 -> -1; bnAb 1: B 0.5, C 1/3 -> -1/6;
    # bnAb 2 has one B strain only, so min_abs=2 drops it
    diffs = bsc.paired_diff(HIT, MEASURED, [0, 1, 2], COLS_C, COLS_B, min_abs=2)
    assert list(diffs) == pytest.approx([-1.0, -1 / 6])


def test_paired_diff_keeps_thin_bnabs_at_min_abs_one():
    # bnAb 2: B {strain 1} rate 0, C {2,4} rate 0.5 -> +0.5
    diffs = bsc.paired_diff(HIT, MEASURED, [0, 1, 2], COLS_C, COLS_B, min_abs=1)
    assert list(diffs) == pytest.approx([-1.0, -1 / 6, 0.5])


def test_paired_diff_empty_when_no_bnab_qualifies():
    assert bsc.paired_diff(HIT, MEASURED, [2], COLS_C, COLS_B, min_abs=2).size == 0


# --- summarize ---------------------------------------------------------------

def test_summarize_reports_mean_ci_and_sign_count():
    out = bsc.summarize(np.array([-1.0, -1 / 6]))
    assert out["n_abs"] == 2
    assert out["mean"] == pytest.approx(-7 / 12)
    assert out["frac_pos"] == 0.0
    # sd(ddof=1) = 5*sqrt(2)/12, so se = sd/sqrt(2) = 5/12
    assert out["se"] == pytest.approx(5 / 12)
    assert out["ci_low"] == pytest.approx(out["mean"] - 1.96 * out["se"])
    assert out["ci_high"] == pytest.approx(out["mean"] + 1.96 * out["se"])


def test_summarize_empty_is_nan():
    out = bsc.summarize(np.array([]))
    assert out["n_abs"] == 0
    assert np.isnan(out["mean"])


# --- mh_paired_diff ----------------------------------------------------------

def test_mh_paired_diff_stratifies_on_difficulty_bins():
    # bins: 0,1,2 -> 0 (B and C); 3,4 -> 1 (C only). Only bin 0 contributes:
    # bnAb 0 (0-1)*1, bnAb 1 (1-0.5)*1 -> -0.5 / 2
    bin_of = np.array([0, 0, 0, 1, 1])
    value = bsc.mh_paired_diff(HIT, MEASURED, [0, 1], COLS_C, COLS_B, bin_of)
    assert value == pytest.approx(-0.25)


def test_mh_paired_diff_nan_without_shared_strata():
    bin_of = np.array([0, 0, 1, 1, 1])  # B only in bin 0, C only in bin 1
    assert np.isnan(bsc.mh_paired_diff(HIT, MEASURED, [0], COLS_C, COLS_B,
                                       bin_of))


# --- reference_breadth -------------------------------------------------------

def test_reference_breadth_renormalises_over_measured_families():
    # bnAb 0: B rate 1.0, C rate 0.0; weights B .75 C .25 -> .75
    assert bsc.reference_breadth(HIT[0], MEASURED[0], SUBTYPES,
                                 {"B": 0.75, "C": 0.25}, min_abs=2) == \
        pytest.approx(0.75)
    # G is absent from the panel: its weight is dropped, not counted as 0
    assert bsc.reference_breadth(HIT[0], MEASURED[0], SUBTYPES,
                                 {"B": 0.5, "C": 0.25, "G": 0.25},
                                 min_abs=2) == pytest.approx(2 / 3)


def test_reference_breadth_falls_back_to_plain_breadth():
    no_weights = bsc.reference_breadth(HIT[0], MEASURED[0], SUBTYPES, {}, min_abs=2)
    plain = HIT[0][MEASURED[0]].mean()
    assert no_weights == pytest.approx(plain)


# --- permutation_p -----------------------------------------------------------

def _one_family_perm(seed=0):
    subtypes = np.array(["B"] * 5)
    return bsc.permutation_p(HIT, MEASURED, subtypes, [0, 1], "C", 0.0,
                             n_perm=20, seed=seed)


def test_permutation_p_is_one_without_a_contrast_family():
    # no C strain exists, so every permutation gives an empty diff == observed 0
    assert _one_family_perm() == 1.0


def test_permutation_p_is_reproducible_with_a_seed():
    first = bsc.permutation_p(HIT, MEASURED, SUBTYPES, [0, 1], "C", 0.3,
                              n_perm=50, seed=3)
    second = bsc.permutation_p(HIT, MEASURED, SUBTYPES, [0, 1], "C", 0.3,
                               n_perm=50, seed=3)
    assert first == second
    assert 0.0 < first <= 1.0


# --- bh_adjust ---------------------------------------------------------------

def test_bh_adjust_matches_a_hand_computation():
    # sorted p 0.002, 0.01, 0.03, 0.04 -> raw q 0.008, 0.02, 0.04, 0.04
    assert bsc.bh_adjust([0.01, 0.04, 0.03, 0.002]) == \
        pytest.approx([0.02, 0.04, 0.04, 0.008])


def test_bh_adjust_empty_and_single():
    assert bsc.bh_adjust([]) == []
    assert bsc.bh_adjust([0.2]) == pytest.approx([0.2])


# --- patient collapsing ------------------------------------------------------

def test_virus_patients_reads_the_name_column_and_keeps_unknowns(tmp_path):
    path = tmp_path / "viruses.txt"
    path.write_text("---Virus name\tSubtype\tPatient code(ID)\n"
                    "s0\tB\tP1\ns1\tC\t\n")
    assert bsc.virus_patients(str(path)) == {"s0": "P1", "s1": "s1"}


def test_collapse_patients_keeps_the_first_virus_per_patient():
    from src.bnab_coverage import Panel
    panel = Panel(["b1"], ["CD4bs"], ["s0", "s1", "s2"],
                  np.array([[1.0, 2.0, 3.0]]), np.zeros((3, 1), bool))
    out = bsc.collapse_patients(panel, {"s0": "P1", "s1": "P2", "s2": "P1"})
    assert out.strains == ["s0", "s1"]
    assert list(out.ic50[0]) == [1.0, 2.0]
