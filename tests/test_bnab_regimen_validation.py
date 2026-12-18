"""Network-free tests for the measured-cocktail validation in tools/."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import bnab_regimen_validation as bv  # noqa: E402
from src import bnab_coverage as bc  # noqa: E402


def test_regimen_components_parses_and_requires_known_parts():
    known = {"A", "B", "C"}
    assert bv.regimen_components("A+B", known) == ["A", "B"]
    assert bv.regimen_components("A/B/C", known) == ["A", "B", "C"]
    assert bv.regimen_components("A+Z", known) is None   # Z is not in the panel
    assert bv.regimen_components("A", known) is None     # not a cocktail


def test_class_means_averages_pairs():
    rows = [{"a_class": "X", "b_class": "Y", "excess": -0.1},
            {"a_class": "Y", "b_class": "X", "excess": -0.3},
            {"a_class": "X", "b_class": "X", "excess": 0.2}]
    assert bv.class_means(rows) == {"X|Y": pytest.approx(-0.2),
                                   "X|X": pytest.approx(0.2)}


def _panel():
    # A, B and their cocktail AB on 4 strains; AB hits exactly the union
    return bc.Panel(
        ["A", "B", "AB"],
        ["gp120 CD4bs", "gp120 V3 // V3 glycan (V3g)", "gp120 CD4bs"],
        [f"s{i}" for i in range(4)],
        np.array([[0.1, 0.1, 50, 50],
                  [0.1, 50, 0.1, 50],
                  [0.1, 0.1, 0.1, 50]]),
        np.zeros((4, 2), bool))


def test_regimen_metrics_concordance_and_excess():
    r = bv.regimen_metrics(_panel(), "AB", ["A", "B"], {"CD4bs|V3 glycan": -0.05},
                           min_common=1)
    assert r["n"] == 4
    assert r["concordance"] == 1.0
    assert r["union_coverage"] == pytest.approx(0.75)
    # independence = 1 - 0.5*0.5 = 0.75, so both excesses are 0
    assert r["excess_union"] == pytest.approx(0.0)
    assert r["excess_measured"] == pytest.approx(0.0)
    assert r["class_sum"] == pytest.approx(-0.05)


def test_regimen_metrics_needs_enough_common_strains():
    assert bv.regimen_metrics(_panel(), "AB", ["A", "B"], {}, min_common=5) is None
