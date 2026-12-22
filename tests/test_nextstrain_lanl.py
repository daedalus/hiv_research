"""Network-free tests for the LANL-HIV-DB Nextstrain tools in tools/."""
from __future__ import annotations

import json
import sys
import urllib.error
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import fetch_nextstrain_lanl as fnl  # noqa: E402
import lanl_reference_weights as lrw  # noqa: E402


class FakeResponse:
    """Minimal urlopen response: context manager with read()."""

    def __init__(self, payload: bytes):
        self.payload = payload

    def read(self, size: int = -1) -> bytes:
        if size is None or size < 0:
            data, self.payload = self.payload, b""
            return data
        data, self.payload = self.payload[:size], self.payload[size:]
        return data

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def opener_for(payload: bytes, calls: list | None = None):
    def opener(request, timeout=0):
        assert timeout > 0
        if calls is not None:
            calls.append(request)
        return FakeResponse(payload)
    return opener


def offline_opener(request, timeout=0):
    raise urllib.error.URLError("no route to host")


# A hand-written miniature Auspice dataset: one internal node with two tips,
# the second tip missing country/region and the explicit sampling year.
TINY = json.dumps({
    "version": "v2",
    "meta": {"title": "toy", "colorings": [{"key": "subtype"}]},
    "tree": {
        "name": "root",
        "node_attrs": {"div": 0, "num_date": {"value": 1980.5}},
        "branch_attrs": {"mutations": {}},
        "children": [
            {
                "name": "B.US.03.tip1.HM1",
                "node_attrs": {
                    "num_date": {"value": 2003.7},
                    "subtype": {"value": "B"},
                    "country": {"value": "USA"},
                    "region": {"value": "North America"},
                    "Sampling year": {"value": 2003},
                },
                "branch_attrs": {"mutations": {"nuc": ["A1G", "C2T"]}},
            },
            {
                "name": "C.ZA.11.tip2.KC2",
                "node_attrs": {
                    "num_date": {"value": 2011.2},
                    "subtype": {"value": "C"},
                },
                "branch_attrs": {"mutations": {}},
            },
        ],
    },
})


# --- extract_tips -----------------------------------------------------------

def test_extract_tips_returns_leaves_only_in_document_order():
    tips = fnl.extract_tips(TINY)
    assert [t["name"] for t in tips] == ["B.US.03.tip1.HM1", "C.ZA.11.tip2.KC2"]


def test_extract_tips_keeps_the_tip_attributes():
    first = fnl.extract_tips(TINY)[0]["attrs"]
    assert first["subtype"]["value"] == "B"
    assert first["country"]["value"] == "USA"


def test_extract_tips_keeps_a_tip_with_an_empty_children_list():
    text = TINY.replace('"branch_attrs": {"mutations": {}}\n            }',
                       '"branch_attrs": {"mutations": {}}, "children": []\n            }')
    # the empty-children key must not turn a leaf into an interior node dropped
    assert len(fnl.extract_tips(text)) == 2


def test_extract_tips_rejects_a_non_auspice_json():
    with pytest.raises(ValueError, match="no tree"):
        fnl.extract_tips('{"meta": {"title": "not a dataset"}}')


# --- panel_rows / write_panel ------------------------------------------------

def test_panel_rows_prefer_sampling_year_and_floor_num_date():
    rows = fnl.panel_rows(fnl.extract_tips(TINY))
    assert rows[0] == {"strain": "B.US.03.tip1.HM1", "subtype": "B",
                       "country": "USA", "region": "North America",
                       "year": 2003, "num_date": 2003.7}
    # no Sampling year attribute: the decimal num_date floors to the year
    assert rows[1]["year"] == 2011


def test_panel_rows_leave_missing_fields_empty():
    rows = fnl.panel_rows(fnl.extract_tips(TINY))
    assert rows[1]["country"] == ""
    assert rows[1]["region"] == ""


def test_write_panel_round_trips(tmp_path):
    rows = fnl.panel_rows(fnl.extract_tips(TINY))
    path = tmp_path / "panel.tsv"
    fnl.write_panel(rows, str(path))
    lines = path.read_text().splitlines()
    assert lines[0] == "\t".join(fnl.PANEL_COLUMNS)
    assert lines[1].split("\t")[0] == "B.US.03.tip1.HM1"
    assert lines[2].split("\t")[2] == ""      # missing country stays empty


# --- fetch_dataset caching --------------------------------------------------

def test_fetch_dataset_skips_the_download_when_the_panel_exists(tmp_path):
    (tmp_path / "env_panel.tsv").write_text("strain\n")
    calls = []
    fnl.fetch_dataset("env", str(tmp_path), opener=opener_for(TINY.encode(), calls))
    assert calls == []


def test_fetch_dataset_parses_a_cached_json_without_network(tmp_path):
    (tmp_path / "env.json").write_text(TINY)
    fnl.fetch_dataset("env", str(tmp_path), opener=offline_opener)
    assert "B.US.03.tip1.HM1" in (tmp_path / "env_panel.tsv").read_text()


def test_fetch_dataset_reports_offline_clearly(tmp_path):
    with pytest.raises(SystemExit, match="Offline"):
        fnl.fetch_dataset("env", str(tmp_path), opener=offline_opener)
    assert not (tmp_path / "env_panel.tsv").exists()


def test_fetch_dataset_force_downloads_again(tmp_path):
    (tmp_path / "env_panel.tsv").write_text("strain\n")
    calls = []
    fnl.fetch_dataset("env", str(tmp_path), force=True,
                      opener=opener_for(TINY.encode(), calls))
    assert len(calls) == 1
    assert "C.ZA.11.tip2.KC2" in (tmp_path / "env_panel.tsv").read_text()


# --- family normalisation ---------------------------------------------------

def test_family_merges_sub_subtypes_and_keeps_crf_names():
    assert lrw.family("A1") == lrw.family("A6") == lrw.family("A") == "A"
    assert lrw.family("F2") == "F"
    assert lrw.family("B") == "B"


def test_family_reads_crf_labels_with_and_without_the_prefix():
    assert lrw.family("01_AE") == lrw.family("CRF01_AE") == "01_AE"
    assert lrw.family("CRF20_BG") == "20_BG"


def test_family_rejects_unresolvable_labels():
    # a bare two-letter mosaic, a truncated CRF and a missing label stay unknown
    for label in ("BF", "0107", "CRF158_0107", "CRF203_cpx", "", None):
        assert lrw.family(label) is None


# --- reference_weights ------------------------------------------------------

def test_reference_weights_are_lanl_frequencies_over_known_families():
    rows = [{"subtype": "B"}, {"subtype": "B"}, {"subtype": "A1"},
            {"subtype": ""}, {"subtype": "BF"}]
    weights = lrw.reference_weights(rows)
    assert weights == pytest.approx({"B": 2 / 3, "A": 1 / 3})
    assert sum(weights.values()) == pytest.approx(1.0)


def test_reference_weights_empty_panel_is_empty():
    assert lrw.reference_weights([]) == {}


# --- weighted_identity ------------------------------------------------------

ENTRIES = [("A", "s1"), ("S", "s2"), ("A", "s3")]
LABELS = {"s1": "X", "s2": "X", "s3": "Y"}


def test_weighted_identity_matches_a_hand_computation():
    # group X: s1 True, s2 False -> 0.5; group Y: s3 True -> 1.0
    # uniform 2/3, balanced 0.75, weighted 0.75*0.5 + 0.25*1 = 0.625
    uniform, balanced, weighted = lrw.weighted_identity(
        ENTRIES, LABELS, "A", {"X": 0.75, "Y": 0.25})
    assert uniform == pytest.approx(2 / 3)
    assert balanced == pytest.approx(0.75)
    assert weighted == pytest.approx(0.625)


def test_weighted_identity_renormalises_over_present_groups():
    # only group X is present (mean 0.5): its weight fills the whole mass
    _, _, weighted = lrw.weighted_identity(
        ENTRIES[:2], LABELS, "A", {"X": 0.5, "Z": 0.5})
    assert weighted == pytest.approx(0.5)


def test_weighted_identity_excludes_zero_weight_groups():
    # X carries no reference mass, so only Y's mean (1.0) counts
    _, _, weighted = lrw.weighted_identity(
        ENTRIES, LABELS, "A", {"X": 0.0, "Y": 1.0})
    assert weighted == pytest.approx(1.0)


def test_weighted_identity_falls_back_to_uniform_without_positive_weight():
    uniform, _, weighted = lrw.weighted_identity(
        ENTRIES, LABELS, "A", {"X": 0.0, "Y": 0.0})
    assert weighted == uniform


def test_weighted_identity_empty_position_is_nan():
    values = lrw.weighted_identity([], {}, "A", {"X": 1.0})
    assert all(v != v for v in values)  # NaN


# --- composition ------------------------------------------------------------

def test_tv_distance_is_half_the_l1_distance_over_the_union():
    assert lrw.tv_distance({"B": 2, "C": 1}, {"B": 1, "C": 2}) == pytest.approx(1 / 3)
    # a family missing from one side contributes its whole mass
    assert lrw.tv_distance({"B": 1}, {"C": 1}) == pytest.approx(1.0)
    # counts and frequencies are interchangeable: both sides are normalised
    assert lrw.tv_distance({"B": 2}, {"B": 7}) == pytest.approx(0.0)


def test_tv_mc_p_is_one_for_a_single_family():
    # one family: both distributions are the singleton and TV is always 0
    assert lrw.tv_mc_p({"B": 10}, {"B": 1.0}, n_sim=100, seed=0) == 1.0


def test_tv_mc_p_is_reproducible_with_a_seed():
    counts, weights = {"B": 3, "C": 1}, {"B": 0.5, "C": 0.5}
    assert (lrw.tv_mc_p(counts, weights, n_sim=200, seed=1) ==
            lrw.tv_mc_p(counts, weights, n_sim=200, seed=1))


# --- per-position comparison ------------------------------------------------

def test_compare_columns_skips_thin_positions_and_reports_deltas():
    columns = {0: [("A", "s1"), ("A", "s2"), ("S", "s3")],
               1: [("A", "s1")]}
    rows = lrw.compare_columns(columns, LABELS, "A",
                               {"X": 0.5, "Y": 0.5}, min_coverage=3)
    assert [r["hxb2_pos"] for r in rows] == [1]
    row = rows[0]
    assert row["coverage"] == 3
    assert row["n_groups"] == 2
    assert row["delta_lanl"] == pytest.approx(row["identity_lanl"]
                                             - row["identity_uniform"])


def test_permutation_p_is_one_when_one_group_has_all_labels():
    # a single group: weighted == uniform at every position, delta 0 everywhere
    columns = {0: [("A", f"s{i}") if i % 2 == 0 else ("S", f"s{i}")
                   for i in range(20)]}
    labels = {f"s{i}": "X" for i in range(20)}
    p = lrw.permutation_p(columns, labels, "A", {"X": 1.0}, 0.0,
                          n_perm=20, seed=0)
    assert p == 1.0


def test_permutation_p_is_reproducible_with_a_seed():
    import numpy as np
    columns = {0: [("A", f"s{i}") if i % 2 == 0 else ("S", f"s{i}")
                   for i in range(20)]}
    labels = {f"s{i}": ("X" if i < 10 else "Y") for i in range(20)}
    weights = {"X": 0.9, "Y": 0.1}
    observed = float(np.abs([r["delta_lanl"] for r in
                             lrw.compare_columns(columns, labels, "A",
                                                 weights)]).mean())
    first = lrw.permutation_p(columns, labels, "A", weights, observed,
                              n_perm=50, seed=3)
    second = lrw.permutation_p(columns, labels, "A", weights, observed,
                               n_perm=50, seed=3)
    assert first == second
    assert 0.0 < first <= 1.0


def test_regression_permutation_p_ignores_label_order():
    # labels come from set iteration elsewhere; hash order must not change p
    columns = {0: [("A", f"s{i}") if i % 2 == 0 else ("S", f"s{i}")
                   for i in range(20)]}
    labels = {f"s{i}": ("X" if i < 10 else "Y") for i in range(20)}
    weights = {"X": 0.9, "Y": 0.1}
    observed = 0.25
    reordered = dict(reversed(list(labels.items())))
    first = lrw.permutation_p(columns, labels, "A", weights, observed,
                              n_perm=30, seed=5)
    second = lrw.permutation_p(columns, reordered, "A", weights, observed,
                               n_perm=30, seed=5)
    assert first == second


def test_panel_rows_leave_a_missing_date_empty():
    data = json.loads(TINY)
    del data["tree"]["children"][1]["node_attrs"]["num_date"]
    rows = fnl.panel_rows(fnl.extract_tips(json.dumps(data)))
    assert rows[1]["year"] == ""
    assert rows[1]["num_date"] == ""
