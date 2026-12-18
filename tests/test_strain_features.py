"""Network-free tests for the per-strain feature analysis in tools/."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import strain_features as sf  # noqa: E402
from src import bnab_coverage as bc  # noqa: E402


def test_match_strain_finds_the_panel_name():
    known = {"0013095_2_11", "ZENV32_0111_5"}
    assert sf.match_strain(">C.IN.2000.0013095_2_11.EF117267", known) == "0013095_2_11"
    assert sf.match_strain(">X.Y.Z.nope.ACC", known) is None


def test_pngs_count_ignores_gaps_and_proline():
    # ungapped NST NST NPS: three sequons by eye, but N-P-S is not a sequon
    assert sf.pngs_count("NSTN-S-TNPS") == 2


def test_strain_table_resistance_and_features():
    panel = bc.Panel(
        ["A1", "A2", "A3"], ["gp120 CD4bs"] * 3, ["s0", "s1", "s2"],
        np.array([[0.1, 50, 50],
                  [50, 0.1, 50],
                  [50, 50, 0.1]]), np.zeros((3, 1), bool))
    seqs = {  # s0 measured against all three, s1 too, s2 has no sequence
        "s0": "NST" + "-" * 10,
        "s1": "N-S-T" + "-" * 10,
    }
    rows = sf.strain_table(panel, seqs, {"s0": {"Subtype": "B"}}, min_abs=3)
    by = {r["strain"]: r for r in rows}
    assert set(by) == {"s0", "s1"}
    # each strain is neutralised by exactly one of three bnAbs
    assert by["s0"]["resistance"] == pytest.approx(2 / 3)
    assert by["s0"]["pngs"] == 1 and by["s1"]["pngs"] == 1
    assert by["s0"]["subtype"] == "B" and by["s1"]["subtype"] == ""


def test_permutation_p_is_seeded():
    x = [1, 2, 3, 4, 5, 6]
    y = [2, 1, 4, 3, 6, 5]
    assert sf.permutation_p(x, y, n_perm=100, seed=0) == \
        sf.permutation_p(x, y, n_perm=100, seed=0)


def test_min_detectable_rho_shrinks_with_n():
    assert sf.min_detectable_rho(100) > sf.min_detectable_rho(1000)
    assert np.isnan(sf.min_detectable_rho(3))


def test_subtype_test_needs_two_filled_groups():
    rows = [{"subtype": "B", "resistance": 0.5}] * 10
    assert np.isnan(sf.subtype_test(rows, n_perm=10)["p"])
    rows += [{"subtype": "C", "resistance": 0.9}] * 10
    out = sf.subtype_test(rows, n_perm=50, seed=0)
    assert out["n_groups"] == 2 and 0.0 < out["p"] <= 1.0
