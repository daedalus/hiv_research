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


def test_header_subtype_reads_the_lanl_field():
    assert sbc.header_subtype("C.IN.0013095_2_11.EF117267") == "C"
    assert sbc.header_subtype("B.FR.HXB2.K03455") == "B"
    assert sbc.header_subtype("07_BC.CN.98CN009.AY669747") == "07_BC"


def test_identities_skips_thin_profiles():
    import numpy as np
    b = np.array([ord("A"), ord("G"), ord("C")], dtype=np.int16)
    C = np.array([[ord("A"), ord("G"), ord("C")],   # all three match
                  [ord("A"), ord("A"), ord("A")],   # one of three matches
                  [ord("G"), ord("A"), ord("G")]],  # none matches
                 dtype=np.int16)
    out = sbc.identities(b, C, min_shared=3)
    assert out[0] == pytest.approx(1.0)
    assert out[1] == pytest.approx(1 / 3)
    assert out[2] == pytest.approx(0.0)
    # a missing position is not shared, so this row is too thin to score
    thin = np.array([ord("A"), -1, ord("C")], dtype=np.int16)
    assert np.isnan(sbc.identities(thin, C[:1], min_shared=3)[0])


def test_merge_labels_prefers_ncbi_and_fills_gaps():
    ncbi = {"a": "B", "b": None, "c": "C"}
    curated = {"b": "A1", "c": "B", "d": "G"}
    assert sbc.merge_labels(ncbi, curated) == \
        {"a": "B", "b": "A1", "c": "C", "d": "G"}


def test_shortlist_crossings_counts_only_exposed(tmp_path):
    csv_path = tmp_path / "exposure.csv"
    csv_path.write_text("hxb2_pos,hxb2_aa,region,frac_identical,"
                        "cluster_robustness,rel_sasa,score\n"
                        "10,A,env,0,0,0.5,0\n"
                        "20,A,env,0,0,0.1,0\n")
    rows = [{"hxb2_pos": 10, "identity_uniform": 0.90, "identity_balanced": 0.80},
            {"hxb2_pos": 20, "identity_uniform": 0.90, "identity_balanced": 0.80},
            {"hxb2_pos": 10, "identity_uniform": 0.80, "identity_balanced": 0.90}]
    # position 10 is exposed (0.5 >= 0.20) and crosses both ways; 20 is buried
    assert sbc.shortlist_crossings(rows, str(csv_path)) == 2
    assert sbc.shortlist_crossings(rows, str(tmp_path / "missing.csv")) is None


def test_shortlist_crossings_can_read_another_estimate(tmp_path):
    csv_path = tmp_path / "exposure.csv"
    csv_path.write_text("hxb2_pos,hxb2_aa,region,frac_identical,"
                        "cluster_robustness,rel_sasa,score\n"
                        "10,A,env,0,0,0.5,0\n")
    rows = [{"hxb2_pos": 10, "identity_uniform": 0.90,
             "identity_balanced": 0.90, "identity_lanl": 0.80}]
    # only the LANL-weighted estimate crosses the robust threshold here
    assert sbc.shortlist_crossings(rows, str(csv_path),
                                   column="identity_lanl") == 1
