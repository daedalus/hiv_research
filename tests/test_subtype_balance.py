"""Network-free tests for the subtype-balanced conservation tool in tools/."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import subtype_balanced_conservation as sbc  # noqa: E402


def test_parse_subtypes_reads_the_note_and_keeps_missing():
    text = ("LOCUS       A1\nACCESSION   A1\n"
            "                     /note=\"subtype: CRF01_AE\"\n//\n"
            "LOCUS       A2\nACCESSION   A2\n//\n")
    assert sbc.parse_subtypes(text) == {"A1": "CRF01_AE", "A2": None}


def test_kept_groups_drops_thin_subtypes():
    counts = {"B": 3, "C": 2, "A": 3}
    assert sbc.kept_groups(counts, min_group=3) == {"B", "A"}


def test_identity_estimates_weights_groups_equally():
    # group X has two identical A's, group Y one S: uniform is 2/3,
    # equal-group weight is (1 + 0) / 2
    entries = [("A", "s1"), ("A", "s2"), ("S", "s3")]
    labels = {"s1": "X", "s2": "X", "s3": "Y"}
    uniform, balanced = sbc.identity_estimates(entries, labels, "A")
    assert uniform == pytest.approx(2 / 3)
    assert balanced == pytest.approx(0.5)


def test_compare_columns_is_one_based_and_skips_thin_positions():
    columns = {0: [("A", "s1"), ("A", "s2")], 1: [("S", "s1")]}
    labels = {"s1": "X", "s2": "Y"}
    rows = sbc.compare_columns(columns, labels, "AS", min_coverage=2)
    assert [r["hxb2_pos"] for r in rows] == [1]
    assert rows[0]["hxb2_aa"] == "A"
    # one sequence per group at position 1: uniform = balanced = 1
    assert rows[0]["identity_uniform"] == pytest.approx(1.0)
    assert rows[0]["identity_balanced"] == pytest.approx(1.0)
