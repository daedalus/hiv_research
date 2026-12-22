"""Tests for tools/data_integrity_check.py (network-free).

The detectors mirror the checks in Pachter's "The unreasonable effectiveness of
affine transformations" (2026): duplicate series up to an affine map, values
repeated across columns, constant products (mean x SE), and cross-file reuse.
Each detector is tested on hand-derived toy inputs plus edge cases: empty
input, one point, constant series, gaps, negative slope, tolerance boundary.
"""
from __future__ import annotations

import hashlib
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import data_integrity_check as dic  # noqa: E402


# --- affine_relation --------------------------------------------------------

def test_affine_relation_recovers_slope_and_intercept():
    a, b = dic.affine_relation([1, 2, 3, 4], [3, 5, 7, 9])
    assert a == pytest.approx(2.0)
    assert b == pytest.approx(1.0)


def test_affine_relation_negative_slope():
    a, b = dic.affine_relation([0, 1, 2], [1, -1, -3])
    assert a == pytest.approx(-2.0)
    assert b == pytest.approx(1.0)


def test_affine_relation_none_when_not_affine():
    assert dic.affine_relation([0, 1, 2], [0, 1, 3]) is None


def test_affine_relation_compares_only_common_positions():
    x = [1, None, 2, 3]
    y = [3, 99, 5, 7]  # 99 is ignored: x has no value there
    a, b = dic.affine_relation(x, y)
    assert (a, b) == pytest.approx((2.0, 1.0))


def test_affine_relation_widest_pair_skips_gaps_at_extremes():
    # common points are (1, 2) and (3, 8): the x extremes 0 and 2 are gaps in y
    assert dic.affine_relation([0, 1, 2, 3], [None, 2, None, 8]) == pytest.approx((3.0, -1.0))


def test_affine_relation_ignores_nan_and_inf():
    x = [0.0, float("nan"), 1.0, float("inf"), 2.0]
    y = [1.0, 5.0, 3.0, 5.0, 5.0]
    assert dic.affine_relation(x, y) == pytest.approx((2.0, 1.0))


def test_affine_relation_needs_two_common_points():
    assert dic.affine_relation([1, None, None], [2, 3, 4]) is None


def test_affine_relation_constant_x_maps_to_constant_y():
    # a constant x can only produce a constant y; slope is then undetermined
    assert dic.affine_relation([1, 1, 1], [5, 5, 5]) == (0.0, 5.0)
    assert dic.affine_relation([1, 1, 1], [5, 6, 5]) is None


def test_affine_relation_constant_y_has_slope_zero():
    assert dic.affine_relation([1, 2, 3], [4, 4, 4]) == (0.0, 4.0)


def test_affine_relation_tolerance_boundary():
    # the map is fitted on the widest-spread pair (0, 2); point 1 is the check
    x = [0, 1, 2]
    assert dic.affine_relation(x, x) is not None
    near = [0, 1, 2 + 0.5 * dic.DEFAULT_TOL]   # residual 0.25 tol at point 1
    assert dic.affine_relation(x, near) is not None
    far = [0, 1, 2 + 3 * dic.DEFAULT_TOL]      # residual 1.5 tol at point 1
    assert dic.affine_relation(x, far) is None


# --- affine_groups ----------------------------------------------------------

def test_affine_groups_groups_scaled_copies():
    cols = {"a": [1, 2, 3, 5], "b": [3, 5, 7, 11], "c": [0, 1, 0, 1]}
    groups = {frozenset(g) for g in dic.affine_groups(cols)}
    assert groups == {frozenset({"a", "b"}), frozenset({"c"})}


def test_affine_groups_negative_slope():
    cols = {"x": [0, 1, 2], "y": [1, -1, -3]}
    groups = {frozenset(g) for g in dic.affine_groups(cols)}
    assert frozenset({"x", "y"}) in groups


def test_affine_groups_constants_form_one_group():
    cols = {"a": [1, 1, 1], "b": [7, 7, 7], "c": [1, 2, 3]}
    groups = {frozenset(g) for g in dic.affine_groups(cols)}
    assert frozenset({"a", "b"}) in groups
    assert frozenset({"c"}) in groups


def test_affine_groups_near_miss_stays_separate():
    cols = {"a": [0, 1, 2], "b": [0, 1, 2 + 100 * dic.DEFAULT_TOL]}
    groups = {frozenset(g) for g in dic.affine_groups(cols)}
    assert frozenset({"a", "b"}) not in groups


def test_affine_groups_needs_three_common_points():
    # two points always determine a map, so a 2-point agreement is vacuous
    two = {"a": [1, 2, None], "b": [5, 7, 9]}
    assert all(len(g) == 1 for g in dic.affine_groups(two))
    three = {"a": [1, 2, 4], "b": [5, 7, 11]}
    assert any(len(g) == 2 for g in dic.affine_groups(three))


def test_affine_groups_constant_does_not_join_varying():
    # a constant is affine to anything with slope 0; that proves nothing
    cols = {"vary": [1, 2, 3], "flat": [5, 5, 5]}
    assert all(len(g) == 1 for g in dic.affine_groups(cols))


def test_affine_groups_empty_and_single():
    assert dic.affine_groups({}) == []
    assert dic.affine_groups({"a": [1, 2, 3]}) == [["a"]]


# --- repeated_values --------------------------------------------------------

def test_repeated_values_across_columns():
    cols = {"a": [1.0, 2.0], "b": [3.0, 1.0]}
    repeats = dic.repeated_values(cols)
    assert set(repeats) == {1.0}
    assert [(c, i) for c, i in repeats[1.0]] == [("a", 0), ("b", 1)]


def test_repeated_values_within_one_column_only_is_not_reported():
    assert dic.repeated_values({"a": [1.0, 1.0]}) == {}


def test_repeated_values_rounds_to_decimals():
    cols = {"a": [1.000000004], "b": [1.000000001]}
    assert set(dic.repeated_values(cols, decimals=8)) == {1.0}


# --- constant_series --------------------------------------------------------

def test_constant_series():
    assert dic.constant_series([2.0, 2.0, 2.0]) == pytest.approx(2.0)
    assert dic.constant_series([1.0, 1.0, 1.0 + 0.5 * dic.DEFAULT_TOL]) is not None
    assert dic.constant_series([1.0, 2.0]) is None
    assert dic.constant_series([]) is None


def test_constant_series_skips_gaps():
    assert dic.constant_series([None, 3.0, None, 3.0]) == pytest.approx(3.0)


# --- multiset_intersection --------------------------------------------------

def test_multiset_intersection_keeps_min_counts():
    got = dic.multiset_intersection([1, 1, 2], [1, 2, 2])
    assert got == {1.0: 1, 2.0: 1}


def test_multiset_intersection_rounds():
    got = dic.multiset_intersection([1.000000001], [1.000000004], decimals=8)
    assert got == {1.0: 1}


# --- load_table -------------------------------------------------------------

def test_load_table_csv_with_missing_cells(tmp_path):
    path = tmp_path / "t.csv"
    path.write_text("x,y\n1,NA\n2,4\n,5\n")
    table = dic.load_table(str(path))
    assert table["x"] == [1.0, 2.0, None]
    assert table["y"] == [None, 4.0, 5.0]


def test_load_table_tsv(tmp_path):
    path = tmp_path / "t.tsv"
    path.write_text("x\ty\n1\t2\n3\t4\n")
    assert dic.load_table(str(path)) == {"x": [1.0, 3.0], "y": [2.0, 4.0]}


def test_load_table_ragged_rows_pad_with_missing(tmp_path):
    path = tmp_path / "t.csv"
    path.write_text("x,y\n1,2\n3\n")
    assert dic.load_table(str(path))["y"] == [2.0, None]


# --- affine_shift_relation --------------------------------------------------

def test_shift_finds_offset_copy():
    base = [0, 1, 2, 3, 4]
    y = [None, None, 10, 12, 14, 16, 18]   # y[i + 2] = 2 * base[i] + 10
    match = dic.affine_shift_relation(base, y)
    assert match.shift == 2
    assert match.start == 0
    assert match.length == 5
    assert (match.slope, match.intercept) == pytest.approx((2.0, 10.0))


def test_shift_negative_offset():
    x = [None, None, 1, 2, 3]
    y = [2, 4, 6]                          # y[i - 2] = 2 * x[i]
    match = dic.affine_shift_relation(x, y)
    assert match.shift == -2
    assert match.length == 3
    assert match.slope == pytest.approx(2.0)


def test_shift_longest_run_wins():
    x = [0, 1, 2, 3, 4]
    y = [0, 1, 2, 3, 4]
    # every shift fits an arithmetic sequence, but shift 0 has the longest run
    match = dic.affine_shift_relation(x, y)
    assert (match.shift, match.length) == (0, 5)


def test_shift_none_for_unrelated():
    assert dic.affine_shift_relation([0, 1, 2, 5], [9, 3, 7, 1]) is None


def test_shift_min_run():
    assert dic.affine_shift_relation([0, 1], [5, 7, 9], min_run=4) is None


def test_shift_run_breaks_at_gaps():
    x = [0, 1, 2, None, 4, 5, 6]
    y = [0, 1, 2, 3, 4, 5, 6]
    assert dic.affine_shift_relation(x, y, min_run=4) is None


# --- piecewise_affine -------------------------------------------------------

def test_piecewise_two_segments():
    x = [0, 1, 2, 3, 4, 5]
    y = [0, 2, 4, 10, 12, 14]               # 2x, then 2x + 4
    segments = dic.piecewise_affine(x, y)
    assert len(segments) == 2
    first, second = segments
    assert first[:2] == (0, 2)
    assert (first[2], first[3]) == pytest.approx((2.0, 0.0))
    assert second[:2] == (3, 5)
    assert (second[2], second[3]) == pytest.approx((2.0, 4.0))


def test_piecewise_dp_finds_segment_after_a_failed_one():
    # greedy would consume point 1 in the failed first segment and lose 1..3
    segments = dic.piecewise_affine([10, 12, 14, 16], [4, 10, 12, 14])
    assert [(s[0], s[1]) for s in segments] == [(1, 3)]


def test_piecewise_min_segment_drops_short_tail():
    segments = dic.piecewise_affine([0, 1, 2, 3], [0, 2, 4, 9])
    assert [s[:2] for s in segments] == [(0, 2)]


def test_piecewise_skips_gaps():
    segments = dic.piecewise_affine([0, None, 1, 2, 3], [0, 99, 2, 4, 6])
    assert len(segments) == 1
    assert segments[0][4] == 4            # four common points


# --- null calibration -------------------------------------------------------

def test_pair_count_counts_duplicated_pairs():
    cols = {"a": [1, 2, 3], "b": [3, 5, 7], "c": [0, 1, 0]}
    assert dic.affine_pair_count(cols) == 1
    cols["d"] = [5, 7, 9]                  # a, b, d are pairwise affine
    assert dic.affine_pair_count(cols) == 3


def test_pair_count_ignores_constants():
    assert dic.affine_pair_count({"a": [1, 1, 1], "b": [7, 7, 7]}) == 0


def test_null_shuffle_is_seeded():
    cols = {"a": [1, 2, 3], "b": [3, 5, 7]}
    first = dic.null_affine_matches(cols, n_perm=5, seed=0)
    assert first == dic.null_affine_matches(cols, n_perm=5, seed=0)
    assert len(first) == 5


def test_null_constants_never_count():
    cols = {"a": [1, 1, 1], "b": [7, 7, 7]}
    assert dic.null_affine_matches(cols, n_perm=5, seed=1) == [0] * 5


def test_empirical_p():
    assert dic.empirical_p(5, [0, 1, 2, 3]) == pytest.approx(1 / 5)
    assert dic.empirical_p(0, [0, 0, 0, 0]) == pytest.approx(1.0)
    assert dic.empirical_p(9, [0, 1, 2, 3]) == pytest.approx(1 / 5)


# --- CLI helpers ------------------------------------------------------------

def test_parse_spec_splits_at_last_colon():
    assert dic.parse_spec("data/x.csv:col") == ("data/x.csv", "col")
    assert dic.parse_spec("a:b.csv:col") == ("a:b.csv", "col")


def test_parse_spec_requires_column():
    with pytest.raises(SystemExit):
        dic.parse_spec("data/x.csv")


# --- manifest ---------------------------------------------------------------

def test_file_digest_is_sha256(tmp_path):
    path = tmp_path / "f.bin"
    path.write_bytes(b"abc")
    assert dic.file_digest(str(path)) == hashlib.sha256(b"abc").hexdigest()


def test_manifest_roundtrip(tmp_path):
    data = tmp_path / "d.csv"
    data.write_text("x\n1\n")
    manifest = dic.load_manifest(str(tmp_path / "MANIFEST.json"))
    dic.record(manifest, str(data), url="https://example.invalid/d.csv",
               note="toy", root=str(tmp_path))
    path = tmp_path / "MANIFEST.json"
    dic.save_manifest(manifest, str(path))
    again = dic.load_manifest(str(path))
    entry = again["d.csv"]
    assert entry["url"] == "https://example.invalid/d.csv"
    assert entry["note"] == "toy"
    assert entry["sha256"] == hashlib.sha256(b"x\n1\n").hexdigest()
    assert entry["bytes"] == 4


def test_verify_reports_ok_missing_and_mismatch(tmp_path):
    good = tmp_path / "good.csv"
    good.write_text("x\n1\n")
    gone = tmp_path / "gone.csv"
    gone.write_text("x\n2\n")
    manifest = dic.load_manifest(str(tmp_path / "MANIFEST.json"))
    for path in (good, gone):
        dic.record(manifest, str(path), root=str(tmp_path))
    gone.unlink()
    status = dic.verify(manifest, root=str(tmp_path))
    assert status["good.csv"] == "ok"
    assert status["gone.csv"] == "missing"
    good.write_text("x\n999\n")
    assert dic.verify(manifest, root=str(tmp_path))["good.csv"] == "mismatch"
