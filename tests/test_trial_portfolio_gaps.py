"""Tests for the trial-portfolio gap tool (network-free)."""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import trial_portfolio_gaps as tpg  # noqa: E402


def test_empty_cells_hand_derived():
    # both targets seen with both types: no empty cell
    assert tpg.empty_cells(pd.Series(["A", "A", "B", "B"]),
                           pd.Series(["x", "y", "x", "y"])) == 0
    # A only ever with x, B only with y: two empty cells
    assert tpg.empty_cells(pd.Series(["A", "A", "B", "B"]),
                           pd.Series(["x", "x", "y", "y"])) == 2
    assert tpg.empty_cells(pd.Series(["A", "A", "B"]),
                           pd.Series(["x", "x", "y"])) == 2
    # a single type column: every target has a count -> no empty cell
    assert tpg.empty_cells(pd.Series(["A", "B"]), pd.Series(["x", "x"])) == 0
