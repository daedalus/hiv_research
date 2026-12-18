"""Tests for tools/ati_immune_control.py (pure functions, no data files)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import ati_immune_control as ac  # noqa: E402
from src import reservoir_model as rm  # noqa: E402


def test_immune_params_applies_both_knobs_without_mutating_input():
    P = rm.Params()
    before = (P.deltaI, P.k)
    Q = ac.immune_params(P, kill_extra=0.2, neut_frac=0.5)
    base = rm.ati_params(P)
    assert Q.deltaI == pytest.approx(base.deltaI + 0.2)
    assert Q.k == pytest.approx(base.k * 0.5)
    assert (P.deltaI, P.k) == before
    assert Q.art == 0.0 and Q.edit == 0.0 and Q.lock == 0.0


def test_immune_params_rejects_full_neutralisation():
    with pytest.raises(ValueError):
        ac.immune_params(rm.Params(), neut_frac=1.0)
    with pytest.raises(ValueError):
        ac.immune_params(rm.Params(), neut_frac=-0.1)


def test_first_crossing_is_the_first_exceedance():
    t = rm.T_ATI + np.array([0.0, 1.0, 2.0, 3.0])
    V = np.array([0.0, 5.0, 20.0, 5.0])
    assert ac.first_crossing(t, V, threshold=10.0) == pytest.approx(2.0)
    assert np.isnan(ac.first_crossing(t, V, threshold=100.0))


def test_crossed_by_uses_the_timepoint():
    t = rm.T_ATI + np.array([0.0, 1.0, 2.0, 3.0])
    V = np.array([0.0, 5.0, 20.0, 5.0])
    assert not ac.crossed_by(t, V, days=1.5, threshold=10.0)
    assert ac.crossed_by(t, V, days=2.5, threshold=10.0)


def test_summarise_median_and_wilson_interval():
    rows = [{"rebound_day": d, "crossed": c}
            for d, c in [(1.0, True), (3.0, True), (5.0, True), (float("nan"), False)]]
    s = ac.summarise(rows)
    assert s["median_days"] == pytest.approx(3.0)  # nanmedian ignores the censored row
    assert s["frac_crossed"] == pytest.approx(0.75)
    assert 0.0 <= s["ci_lo"] < 0.75 < s["ci_hi"] <= 1.0
