"""Network-free tests for the CATNAP-vs-DMS positional profile check in tools/."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import dms_catnap_profile_validation as val  # noqa: E402


def test_to_hxb2_averages_duplicate_positions():
    series = val.to_hxb2(np.array([0.1, 0.3, np.nan, 0.5]),
                         np.array([100.0, 100.0, 101.0, 102.0]))
    assert series[100] == pytest.approx(0.2)
    assert 101 not in series.index       # all-NaN position dropped
    assert series[102] == pytest.approx(0.5)


def test_profile_rho_perfect_and_short():
    a = pd.Series(np.linspace(0, 1, 40), index=range(40))
    assert val.profile_rho(a, a) == pytest.approx(1.0)
    assert np.isnan(val.profile_rho(a.iloc[:10], a.iloc[:10]))


def test_region_positions_uses_hxb2_spans():
    assert val.region_positions([100, 300, 400], ("V3 loop",)) == [300]
    assert val.region_positions([300, 332], ("V3 loop", "V3 glycan (N332)")) == [300, 332]
    assert val.region_positions([100], ()) == []


def test_tolerance_positions_keeps_above_median():
    tol = pd.Series({1: 0.1, 2: 0.5, 3: 0.9})
    assert val.tolerance_positions([1, 2, 3], tol) == [3]
    assert val.tolerance_positions([1, 2, 3], None) == [1, 2, 3]


def test_pair_table_labels_same():
    s = pd.Series(np.linspace(0, 1, 40), index=range(40))
    t = pd.Series(np.linspace(1, 0, 40), index=range(40))
    pairs = val.pair_table({"A": s, "B": t}, {"A": s, "C": t},
                           {"A": "CD4bs", "B": "CD4bs", "C": "V3 glycan"},
                           None, "all")
    assert len(pairs) == 4
    assert pairs.loc[pairs["same"], "catnap_ab"].tolist() == ["A"]
    assert pairs.loc[pairs["same"], "dms_ab"].tolist() == ["A"]


def test_epitope_mode_skips_unclassified_antibodies():
    s = pd.Series(np.linspace(0, 1, 40), index=range(40))
    pairs = val.pair_table({"A": s}, {"A": s}, {"A": "other"}, None, "epitope")
    assert pairs.empty


def test_contrast_is_seeded_and_zero_when_identical():
    rng = np.random.default_rng(0)
    rows = [{"catnap_ab": a, "dms_ab": d, "same": a == d,
             "n_positions": 40, "rho": r} for (a, d), r in
            zip([(a, d) for a in "ABC" for d in "ABC"],
                rng.uniform(0.5, 1.0, 9))]
    pairs = pd.DataFrame(rows)
    first = val.contrast(pairs, "rho", permutations=200, seed=1)
    assert first == val.contrast(pairs, "rho", permutations=200, seed=1)
    zero = val.contrast(pairs.assign(rho=0.5), "rho", permutations=100, seed=0)
    assert zero["contrast"] == pytest.approx(0.0)
