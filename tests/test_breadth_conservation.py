"""Network-free tests for the breadth vs epitope-conservation tool in tools/."""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import breadth_conservation as bconv  # noqa: E402


def test_fi_positions_orders_by_importance_and_drops_insertion_codes(tmp_path):
    path = tmp_path / "x.csv"
    path.write_text("feature,importance,hxb2,aln,HXB2no\n"
                    "1,0.5,459_G,590_G,459\n"
                    "2,9.0,456_R,587_R,456O\n"
                    "3,3.0,10_K,20_K,10\n")
    # highest importance first (9.0, 3.0), insertion code stripped to its integer
    assert bconv.fi_positions(str(path), top=2) == [456, 10]


def _table():
    return pd.DataFrame({
        "conservation_top": [0.1, 0.2, 0.3, 0.4, 0.5, 0.6],
        "breadth": [0.5, 0.4, 0.6, 0.2, 0.9, 0.1],
    })


def test_permutation_p_and_bootstrap_are_seeded():
    a = bconv.permutation_p(_table(), n_perm=50, seed=0)
    b = bconv.permutation_p(_table(), n_perm=50, seed=0)
    assert a == b
    assert 0.0 < a <= 1.0
    lo, hi = bconv.bootstrap_ci(_table(), n_boot=50, seed=0)
    assert lo <= hi
