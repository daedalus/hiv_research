"""Tests for the CATNAP cross-release concordance tool (network-free)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import catnap_release_concordance as cc  # noqa: E402
from src.bnab_coverage import Panel  # noqa: E402


def toy_releases():
    # shared bnAb-strain pairs that are measured in both releases:
    # B-s2: 8 -> 12 (flips the 10 ug/mL threshold), C-s1: 1 -> 1 (identical).
    old = Panel(["A", "B", "C"], ["CD4bs", "MPER", "V2 apex"],
                ["s0", "s1", "s2"],
                np.array([[0.5, 5.0, np.nan],
                          [20.0, np.nan, 8.0],
                          [1.0, 1.0, np.nan]]),
                np.zeros((3, 5), bool))
    new = Panel(["B", "C", "D"], ["MPER", "V2 apex", "CD4bs"],
                ["s1", "s2", "s3"],
                np.array([[8.0, 12.0, 2.0],
                          [1.0, np.nan, np.nan],
                          [30.0, 30.0, 30.0]]),
                np.zeros((3, 5), bool))
    return old, new


def test_concordance_hand_derived():
    old, new = toy_releases()
    out = cc.concordance(old, new)
    assert out["shared_pairs"] == 2
    assert out["identical_frac"] == pytest.approx(0.5)
    assert out["flip_frac_10"] == pytest.approx(0.5)
    # only two rank-distinct points, so ranks agree despite the flip
    assert out["spearman"] == pytest.approx(1.0)


def test_cocktail_call_diff_hand_derived():
    old, new = toy_releases()
    # s1 is covered in both releases (min 1); s2 is covered only in the old
    # release (8 < 10) and not in the new one (12 >= 10)
    assert cc.cocktail_call_diff(old, new, ("B", "C")) == 1
    # a cocktail with a bnAb missing from one release is not evaluated
    assert cc.cocktail_call_diff(old, new, ("A", "B")) == ""
