"""Tests for tools/catnap_censoring_sensitivity.py (pure functions, no data)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import catnap_censoring_sensitivity as cs  # noqa: E402


def test_ambiguous_mask_at_the_cutoff():
    df = pd.DataFrame({
        "censoring": ["lt", "lt", "gt", "gt", "gt", "eq", "eq"],
        "ic50": [5.0, 50.0, 3.5, 25.0, 10.0, 3.5, 50.0],
    })
    got = cs.ambiguous_mask(df, cutoff=10.0).tolist()
    # "<5" is definitely sensitive, "<50" could straddle; ">3.5" could
    # straddle, ">25" is definitely resistant, ">10" is resistant (strict <);
    # exact values are never ambiguous.
    assert got == [False, True, True, False, False, False, False]


def test_ambiguous_mask_at_another_cutoff():
    df = pd.DataFrame({"censoring": ["gt", "gt"], "ic50": [3.5, 25.0]})
    assert cs.ambiguous_mask(df, cutoff=1.0).tolist() == [False, False]
    assert cs.ambiguous_mask(df, cutoff=50.0).tolist() == [True, True]


def test_impute_resistant_copies_and_touches_only_the_cells():
    ic50 = np.array([[1.0, 2.0], [3.0, 4.0]])
    out = cs.impute_resistant(ic50, [(0, 1), (1, 0)], value=20.0)
    assert out.tolist() == [[1.0, 20.0], [20.0, 4.0]]
    assert ic50.tolist() == [[1.0, 2.0], [3.0, 4.0]]  # input unchanged
