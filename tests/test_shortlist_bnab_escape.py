"""Tests for the cross-track shortlist/bNAb-ReP tool in tools/ (network-free)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import shortlist_bnab_escape as se  # noqa: E402


def test_max_risk_diff_hand_derived():
    values = ["A", "A", "G", "G"]
    resistant = [1, 0, 1, 1]
    # A: mean 0.5 vs rest 1.0 -> 0.5; G: 1.0 vs 0.5 -> 0.5
    assert se.max_risk_diff(values, resistant, min_n=2) == pytest.approx(0.5)
    # neither variant has 3 strains on both sides, so nothing is scored
    assert se.max_risk_diff(values, resistant, min_n=3) == 0.0


def test_max_risk_diff_ignores_gaps_and_unknowns():
    values = ["A", "-", "X", "G"]
    resistant = [1, 1, 1, 0]
    # present residues: A (resistant) and G (sensitive), gaps/X are not variants
    assert se.max_risk_diff(values, resistant, min_n=1) == pytest.approx(1.0)


def test_hxb2_columns_maps_gaps():
    from src.lib import align
    assert se.hxb2_columns("AC-D", "ACDE", align.make_aligner()) == \
        {0: 0, 1: 1, 3: 2}


def test_matched_deltas_matches_on_variant_count():
    variants = {1: 2, 2: 2, 3: 5}
    assoc = {1: 0.4, 2: 0.1, 3: 0.9}
    deltas = se.matched_deltas(variants, assoc, {1}, {2, 3},
                               np.random.default_rng(0))
    assert deltas.tolist() == [pytest.approx(0.3)]  # mate 2 shares nvar 2
    # position 3 has no mate with 5 variants
    assert se.matched_deltas(variants, assoc, {3}, {1, 2},
                             np.random.default_rng(0)).size == 0


def test_sign_permutation_p_bounds():
    # seven equal positive deltas: only the two all-same-sign flips reach 1
    deltas = np.ones(7)
    p = se.sign_permutation_p(deltas, n_perm=2000, seed=0)
    assert 0.0 <= p < 0.05
    assert se.sign_permutation_p(deltas, n_perm=2000, seed=0) == p
    # all-zero deltas: every flip has the observed mean
    assert se.sign_permutation_p(np.zeros(3), n_perm=50, seed=0) == 1.0
    assert np.isnan(se.sign_permutation_p(np.array([])))


def test_position_association_hand_derived():
    # position 0: A carriers have mean 0.85, G carriers 0.15 -> |rd| = 0.7;
    # position 1 is monomorphic, so no variant has both sides.
    profiles = {"s1": {0: "A", 1: "G"}, "s2": {0: "A", 1: "G"},
                "s3": {0: "G", 1: "G"}, "s4": {0: "G", 1: "G"}}
    labels = {"s1": 0.9, "s2": 0.8, "s3": 0.1, "s4": 0.2}
    out = se.position_association(profiles, labels, min_n=2)
    assert out[1] == (pytest.approx(0.7), 2)
    assert out[2] == (0.0, 1)


def test_position_association_needs_both_sides():
    # one carrier of A is below min_n, so the position is not scorable
    profiles = {"s1": {0: "A"}, "s2": {0: "G"}, "s3": {0: "G"}}
    labels = {"s1": 1.0, "s2": 0.0, "s3": 0.0}
    assert se.position_association(profiles, labels, min_n=2) == {}
