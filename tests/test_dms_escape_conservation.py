"""Network-free tests for the DMS escape-conservation tool in tools/."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import dms_escape_conservation as dc  # noqa: E402

POS = list(range(1, 11))


def write_scores(path: Path, values, column: str = "escape_mean") -> None:
    pd.DataFrame({"site": POS, column: values}).to_csv(path, index=False)


def test_hxb2_position_drops_insertion_codes():
    got = dc.hxb2_position(pd.Series(["2a", "10", "184", "x"]))
    assert got.iloc[0] == 2 and got.iloc[1] == 10 and got.iloc[2] == 184
    assert np.isnan(got.iloc[3])


def test_load_scores_takes_the_max_per_position(tmp_path):
    path = tmp_path / "scores.csv"
    pd.DataFrame({"site": ["2a", "2", "10"], "escape_mean": [1.0, 3.0, 2.0]}
                 ).to_csv(path, index=False)
    got = dc.load_scores(str(path), "escape_mean")
    assert got.loc[2] == 3.0 and got.loc[10] == 2.0


def test_top_set_breaks_ties_by_position():
    values = pd.Series([1.0, 1.0, 2.0], index=[30, 10, 20])
    assert dc.top_set(values, 2) == {20, 10}


def test_jaccard_hand():
    assert dc.jaccard({1, 2, 3}, {2, 3, 4}) == 0.5
    assert dc.jaccard({1}, {1}) == 1.0
    assert dc.jaccard(set(), set()) == 0.0


def test_shared_pvalue_is_the_hypergeometric_tail():
    # n=10, k=3: sharing all 3 has probability 1/C(10,3) = 1/120
    assert dc.shared_pvalue(10, 3, 3) == pytest.approx(1 / 120)
    assert dc.shared_pvalue(10, 3, 0) == 1.0
    assert dc.shared_pvalue(10, 3, 1) == pytest.approx(1 - 35 / 120)
    assert dc.shared_pvalue(10, 3, 2) < dc.shared_pvalue(10, 3, 1)


def test_tolerance_matched_keeps_positions_tolerant_in_both():
    common = [1, 2, 3, 4]
    ta = pd.Series([-1.0, 2.0, 3.0, 4.0], index=common)  # above median: 3, 4
    tb = pd.Series([5.0, 1.0, 0.0, 6.0], index=common)   # above median: 1, 4
    assert dc.tolerance_matched(common, ta, tb) == [4]


def test_analyse_on_toy_data(tmp_path):
    base = [10, 9, 8, 7, 6, 5, 4, 3, 2, 1]
    write_scores(tmp_path / "BF520_Env_10-1074_mut_effects_filtered.csv", base)
    write_scores(tmp_path / "TRO11_Env_10-1074_mut_effects_filtered.csv",
                 [10, 9, 8, 7, 6, 1, 1, 1, 1, 1])
    write_scores(tmp_path / "BF520_Env_3BNC117_mut_effects_filtered.csv",
                 [1, 1, 1, 1, 1, 5, 6, 7, 8, 9])
    write_scores(tmp_path / "TRO11_Env_3BNC117_mut_effects_filtered.csv",
                 [1, 1, 1, 1, 1, 9, 8, 7, 6, 5])
    for strain in ("BF520", "TRO11"):
        write_scores(tmp_path / f"{strain}_func.csv", [-1.0] * 5 + [1.0] * 5,
                     column="effect")

    rows = dc.analyse(str(tmp_path), k=3)
    assert len(rows) == 8
    by = {(r["pair"], r["mode"]): r for r in rows}
    assert by[("same_ab_10-1074", "all")]["shared"] == 3
    assert by[("same_ab_10-1074", "all")]["p"] == pytest.approx(1 / 120)
    assert by[("diff_ab_TRO11", "all")]["shared"] == 0
    assert all(0.0 <= r["q"] <= 1.0 for r in rows)
