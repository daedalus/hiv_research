"""Tests for tools/ati_method_gap.py (pure functions, no data files)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import ati_method_gap as mg  # noqa: E402


def test_paired_ratio_is_the_median_of_finite_pairs():
    a = [2.0, 6.0, np.nan, 4.0]
    b = [1.0, 3.0, 2.0, 2.0]
    assert mg.paired_ratio(a, b) == pytest.approx(2.0)


def test_paired_ratio_ignores_zero_and_nonfinite_denominators():
    assert np.isnan(mg.paired_ratio([5.0], [0.0]))
    assert mg.paired_ratio([6.0, np.inf], [2.0, 1.0]) == pytest.approx(3.0)


def test_summarise_reports_medians_and_paired_scale():
    s = mg.summarise(det=[2.0, 4.0], stoch=[4.0, 8.0],
                     stoch_no_sigma=[4.0, np.nan], v_at_ati=[1.0, 3.0])
    assert s["n"] == 2
    assert s["v_at_ati_median"] == pytest.approx(2.0)
    assert s["det_median"] == pytest.approx(3.0)
    assert s["stoch_median"] == pytest.approx(6.0)
    assert s["stoch_no_sigma_median"] == pytest.approx(4.0)
    assert s["paired_ratio"] == pytest.approx(2.0)


def test_summarise_handles_all_censored():
    s = mg.summarise(det=[1.0], stoch=[np.nan], stoch_no_sigma=[np.nan], v_at_ati=[0.5])
    assert np.isnan(s["stoch_median"]) and np.isnan(s["paired_ratio"])
