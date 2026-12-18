"""Tests for the HIVoligoDB fetcher/analysis tools in tools/ (network-free).

Covers the fetcher's pinned URL and atomic download, the analysis primitives
on hand-derived toy inputs, and one regression test per real-data quirk that
shaped the code:
- SQLite stores every numeric field as TEXT, so a plain ORDER BY puts "9.68"
  above "25.2";
- one published oligonucleotide contains spaces ("CTT WTA TGC ... U").
"""
from __future__ import annotations

import io
import math
import sqlite3
import sys
import urllib.error
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import fetch_hivoligodb as fh  # noqa: E402
import hivoligodb_analysis as ha  # noqa: E402


# --- fetcher ---------------------------------------------------------------

def test_raw_url_pins_commit():
    url = fh.raw_url()
    assert url.startswith(
        "https://raw.githubusercontent.com/joaomiguelsov/HIVoligoDB-database/")
    assert fh.PINNED_COMMIT in url
    assert url.endswith("/" + fh.DB_NAME)


def test_fetch_writes_dest_and_no_partial(tmp_path):
    dest = tmp_path / "db.sqlite"
    payload = b"SQLite format 3\x00payload"

    def opener(url, timeout):
        assert url == "https://example.org/x"
        return io.BytesIO(payload)

    fh.fetch("https://example.org/x", str(dest), opener=opener)
    assert dest.read_bytes() == payload
    assert not (tmp_path / "db.sqlite.part").exists()


def test_fetch_offline_fails_cleanly(tmp_path):
    dest = tmp_path / "db.sqlite"

    def opener(url, timeout):
        raise urllib.error.URLError("offline")

    with pytest.raises(SystemExit):
        fh.fetch("https://example.org/x", str(dest), opener=opener)
    assert not dest.exists()
    assert not (tmp_path / "db.sqlite.part").exists()


# --- parsing and normalisation ---------------------------------------------

def test_parse_span():
    assert ha.parse_span("506-528") == (506, 528)
    assert ha.parse_span(" 506 - 528 ") == (506, 528)
    # adversarial: reversed, empty and garbage spans have no meaning
    assert ha.parse_span("528-506") is None
    assert ha.parse_span("") is None
    assert ha.parse_span("abc") is None


def test_clean_sequence_strips_and_normalises():
    assert ha.clean_sequence("CTT WTA TGC") == "CTTWTATGC"
    assert ha.clean_sequence("AGUGGGG") == "AGTGGGG"  # U -> T for DNA matching
    assert ha.clean_sequence("") == ""


def test_regression_text_numeric_ordering():
    """SQLite stores Value as TEXT: "9.68" sorts above "25.2" lexicographically."""
    assert "9.68" > "25.2"
    assert ha.as_float("9.68") < ha.as_float("25.2")


def test_as_float_empty_is_nan():
    assert ha.as_float("25.81") == pytest.approx(25.81)
    assert math.isnan(ha.as_float(""))
    assert math.isnan(ha.as_float("  "))


# --- sequence matching -----------------------------------------------------

def test_mismatches_iupac():
    assert ha.mismatches("ACGT", "ACGT") == 0
    assert ha.mismatches("ACGT", "ACGA") == 1
    assert ha.mismatches("WCA", "ACA") == 0   # W = A or T
    assert ha.mismatches("WCA", "GCA") == 1
    assert ha.mismatches("NNN", "ACG") == 0   # N matches anything


def test_revcomp():
    assert ha.revcomp("ACGW") == "WCGT"
    assert ha.revcomp("") == ""


def test_translate_standard():
    assert ha.translate("ATGGCC") == "MA"
    assert ha.translate("TAA") == "*"


def test_verify_cds_translation():
    assert ha.verify_cds("ATGGCCTAA", "MA")
    with pytest.raises(SystemExit):
        ha.verify_cds("ATGAAATAA", "MA")


def test_find_binding_forward_reverse_and_ambiguity():
    cds = "A" * 10 + "ATGGCCAAATTT" + "A" * 10
    hit = ha.find_binding("ATGGCC", cds)
    assert (hit["start"], hit["strand"], hit["mismatches"]) == (10, "fwd", 0)
    hit = ha.find_binding("AAATTTGGCCAT", cds)  # reverse complement of 10..22
    assert (hit["start"], hit["strand"], hit["mismatches"]) == (10, "rev", 0)
    assert ha.find_binding("ATGGCN", cds)["mismatches"] == 0


def test_find_binding_ties_take_earliest_forward():
    hit = ha.find_binding("AAAA", "AAAAAAAAAA")
    assert (hit["start"], hit["strand"]) == (0, "fwd")


def test_find_binding_rejects_poor_match():
    assert ha.find_binding("GGGGGGGG", "A" * 30) is None
    assert ha.find_binding("ACGT", "") is None


# --- scoring and joining ---------------------------------------------------

def test_span_mean_ignores_nan_and_is_one_based():
    values = [0.9, float("nan"), 0.5, 0.1]
    assert ha.span_mean(values, 1, 3) == pytest.approx(0.7)
    assert math.isnan(ha.span_mean(values, 2, 2))   # only a NaN in the span
    assert math.isnan(ha.span_mean(values, 10, 12))  # out of range


def test_score_formula_errors_hand_derived():
    rows = [{ha.PIS_COL: "60.00", ha.PIS3_COL: "80.00",
             ha.PPI_COL: "95.00", ha.SCORE_COL: "78.33"}]
    errors = ha.score_formula_errors(rows, ha.metric_columns(list(rows[0])))
    # mean(60, 80, 95) = 78.3333, published 78.33 -> 1/300
    assert errors == pytest.approx([1 / 300])


def test_regression_hiv2_uses_alig02_columns():
    """HIV-2 scores use Alig02 columns; hard-coded Alig01 names skipped it silently."""
    hiv2 = {"Alig02 % of identical sites": "30.00",
            "Alig02 3' end % of identical sites": "60.00",
            "Alig02 % Pairwise Identity": "90.00", "Score": "60.00"}
    columns = ha.metric_columns(list(hiv2))
    assert columns["pis"].startswith("Alig02")
    assert ha.score_formula_errors([hiv2], columns) == pytest.approx([0.0])


def test_window_overlap_pairs_uses_window_midpoint():
    targets = [{ha.ALIGN_SPAN_COL: "100-130", ha.PIS_COL: "50"}]
    windows = [
        {"Alignment": "HIV1", "Measure": "PIS",
         "Position start": "100", "Position end": "130", "Value": "40"},
        {"Alignment": "HIV1", "Measure": "PIS",
         "Position start": "131", "Position end": "161", "Value": "90"},
        {"Alignment": "HIV1", "Measure": "PPI",
         "Position start": "100", "Position end": "130", "Value": "99"},
        {"Alignment": "HIV2", "Measure": "PIS",
         "Position start": "100", "Position end": "130", "Value": "70"},
    ]
    columns = ha.metric_columns([ha.PIS_COL, ha.PPI_COL])
    assert ha.window_overlap_pairs(targets, windows, columns) == [(50.0, 40.0)]


def test_regression_windows_join_on_alignment_not_reference_span():
    """GenomeRegionMax positions are alignment columns (range exceeds the genome)."""
    row = {ha.SPAN_COL: "100-130", ha.ALIGN_SPAN_COL: "500-530",
           ha.PIS_COL: "50"}
    windows = [{"Alignment": "HIV1", "Measure": "PIS",
                "Position start": "100", "Position end": "130", "Value": "40"}]
    columns = ha.metric_columns([ha.PIS_COL])
    assert ha.window_overlap_pairs([row], windows, columns) == []


def test_spearman_permutation_deterministic_and_bounded():
    a = [1, 2, 3, 4, 5, 6, 7]
    b = [1, 2, 3, 4, 5, 6, 7]
    rho, p = ha.spearman_permutation(a, b, n_perm=2000, seed=0)
    assert rho == pytest.approx(1.0)
    # under the null P(|rho_perm| = 1) = 2/7! ~ 4e-4 per draw, so p < 0.01;
    # the exact p depends on the seeded draws, so assert the bound, not a literal
    assert 0.0 <= p < 0.01
    assert ha.spearman_permutation(a, b, n_perm=2000, seed=0) == (rho, p)
    rho_neg, _ = ha.spearman_permutation(a, b[::-1], n_perm=2000, seed=0)
    assert rho_neg == pytest.approx(-1.0)
    rho_nan, p_nan = ha.spearman_permutation([1], [1], n_perm=10, seed=0)
    assert math.isnan(rho_nan) and math.isnan(p_nan)


# --- catalogue quality -----------------------------------------------------

def test_duplicate_sequences():
    rows = [{ha.SEQ_COL: "ACGT"}, {ha.SEQ_COL: "ACGT"}, {ha.SEQ_COL: "ACGA"}]
    assert ha.duplicate_sequences(rows) == [("ACGT", 2)]


def test_invalid_sequences_reports_odd_characters():
    rows = [{ha.SEQ_COL: "CTT WTA TGC"}, {ha.SEQ_COL: "ACGT"},
            {ha.SEQ_COL: "AC-GT"}]
    assert ha.invalid_sequences(rows) == ["CTT WTA TGC", "AC-GT"]


def test_read_rows_roundtrip(tmp_path):
    db = tmp_path / "tiny.sqlite"
    conn = sqlite3.connect(db)
    conn.execute('CREATE TABLE "HIVoligoDB_Articles" ("ArticleID")')
    conn.execute('INSERT INTO "HIVoligoDB_Articles" VALUES (7)')
    conn.commit()
    conn.close()

    ro = ha.connect_ro(str(db))
    try:
        assert ha.read_rows(ro, "HIVoligoDB_Articles") == [{"ArticleID": 7}]
    finally:
        ro.close()


def test_region_rows_best_score_independent_of_pis(tmp_path):
    db = tmp_path / "tiny.sqlite"
    conn = sqlite3.connect(db)
    for virus, table in ha.TARGET_TABLES.items():
        prefix = "Alig01" if virus == "HIV-1" else "Alig02"
        conn.execute('CREATE TABLE "%s" ("Virus","Genomic region",'
                     '"Original name","%s %% of identical sites","Score")'
                     % (table, prefix))
    # trailing space in the region label; a Score but no PIS
    conn.execute('INSERT INTO "HIVoligoDB_SelectTargetsHIV1" '
                 "VALUES ('HIV-1','env ','P1','','50')")
    conn.commit()
    conn.close()

    ro = ha.connect_ro(str(db))
    try:
        rows = {r["region"]: r for r in ha.region_rows(ro)}
    finally:
        ro.close()
    assert rows["env"]["best_score"] == 50.0
    assert rows["env"]["mean_pis"] == ""



# --- uncertainty and nulls -------------------------------------------------

def test_merge_loci():
    assert ha.merge_loci([(1, 5), (6, 10), (20, 25)]) == \
        [[(1, 5), (6, 10)], [(20, 25)]]          # 6 - 5 == LOCUS_GAP merges
    assert ha.merge_loci([(1, 5), (11, 12)]) == [[(1, 5)], [(11, 12)]]
    assert ha.merge_loci([(20, 25), (1, 5)]) == [[(1, 5)], [(20, 25)]]
    assert ha.merge_loci([]) == []


def test_locus_bootstrap_single_group_is_degenerate():
    # one locus: every resample is the same pairs, so the CI collapses on rho
    groups = [[(1.0, 1.0), (2.0, 2.0), (3.0, 3.0)]]
    lo, hi = ha.locus_bootstrap(groups, n_boot=200, seed=0)
    assert lo == pytest.approx(1.0) and hi == pytest.approx(1.0)


def test_locus_bootstrap_deterministic():
    groups = [[(1.0, 3.0), (2.0, 2.0)], [(3.0, 1.0), (4.0, 4.0)],
              [(5.0, 6.0), (6.0, 5.0)]]
    first = ha.locus_bootstrap(groups, n_boot=200, seed=0)
    assert first == ha.locus_bootstrap(groups, n_boot=200, seed=0)
    lo, hi = first
    assert lo <= hi


def test_circular_shift_p_exact():
    # single-position spans: every shift is a rotation of the ranks, and none
    # of the k=1..3 rotations reaches |rho| = 1
    rho, p = ha.circular_shift_p([1, 2, 3, 4], [(1, 1), (2, 2), (3, 3), (4, 4)],
                                [1, 2, 3, 4])
    assert rho == pytest.approx(1.0)
    assert p == 0.0


def test_circular_shift_p_constant_landscape_is_nan():
    rho, p = ha.circular_shift_p([1, 2, 3], [(1, 2), (3, 4)], [5, 5, 5, 5])
    assert math.isnan(rho) and math.isnan(p)
