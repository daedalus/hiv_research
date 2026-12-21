"""Network-free tests for the CATNAP fetcher/converter in tools/."""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import fetch_catnap as fc  # noqa: E402
from src import bnab_coverage as bc  # noqa: E402


def test_parse_ic50_keeps_censoring():
    assert fc.parse_ic50("2.5") == (2.5, "eq")
    assert fc.parse_ic50("<.05") == (0.05, "lt")
    assert fc.parse_ic50(">50") == (50.0, "gt")
    value, flag = fc.parse_ic50("  ")
    assert flag == "" and math.isnan(value)


def test_geomean_is_exp_of_mean_log():
    assert fc.geomean([1.0, 100.0]) == pytest.approx(10.0)
    # a zero (or negative) value is floored, not a domain error
    assert fc.geomean([0.0, 1.0]) == pytest.approx(math.sqrt(fc.MIN_POSITIVE))


def test_long_rows_reads_the_requested_field():
    assay = [{"Antibody": "A", "Virus": "v", "IC50": "0.1", "IC80": "2.5"}]
    rows = fc.long_rows(assay, {}, {}, field="IC80")
    assert rows[0]["ic80"] == 2.5 and "ic50" not in rows[0]


def test_binding_type_accepts_both_column_names():
    # the 2024 file says "Binding Type", the 2020 file says "Type"
    assert fc.binding_type({"Binding Type": "CD4bs"}) == "CD4bs"
    assert fc.binding_type({"Type": "V3"}) == "V3"
    assert fc.binding_type({}) == "unknown"


def test_long_rows_joins_metadata_and_skips_missing():
    assay = [{"Antibody": "A1", "Virus": "v1", "IC50": "0.2", "Reference": "ref",
              "Pubmed ID": "1"},
             {"Antibody": "A1", "Virus": "v2", "IC50": ">50", "Reference": "ref",
              "Pubmed ID": "1"},
             {"Antibody": "A1", "Virus": "v3", "IC50": "", "Reference": "ref",
              "Pubmed ID": "1"}]
    abs_meta = {"A1": {"Binding Type": "CD4bs"}}
    virus_meta = {"v1": {"Subtype": "B", "Tier": "2"}, "v2": {"Subtype": "C"}}
    rows = fc.long_rows(assay, abs_meta, virus_meta)
    assert [r["virus"] for r in rows] == ["v1", "v2"]  # v3 was not measured
    assert rows[0]["binding_class"] == "CD4bs"
    assert rows[1]["censoring"] == "gt" and rows[1]["ic50"] == 50.0
    assert rows[0]["virus_subtype"] == "B"


def test_matrix_roundtrip_keeps_missing_and_quotes_names(tmp_path):
    rows = [{"antibody": "A,1", "virus": "v1", "ic50": 1.0,
             "binding_class": "class, with comma"},
            {"antibody": "A,1", "virus": "v1", "ic50": 4.0,
             "binding_class": "class, with comma"},
            {"antibody": "A,1", "virus": "v2", "ic50": 0.5,
             "binding_class": "class, with comma"},
            {"antibody": "B2", "virus": "v1", "ic50": 100.0,
             "binding_class": "other"}]
    path = tmp_path / "m.csv"
    fc.write_matrix(rows, str(path))
    panel = bc.load_matrix(str(path))
    assert panel.bnabs == ["A,1", "B2"]
    assert panel.classes == ["class, with comma", "other"]
    assert panel.strains == ["v1", "v2"]
    # replicates collapse to the geometric mean; unmeasured stays missing
    assert panel.ic50[0, 0] == pytest.approx(2.0)
    assert panel.ic50[0, 1] == pytest.approx(0.5)
    assert np.isnan(panel.ic50[1, 1])
    # and the missing cell is not read as resistance
    assert bc.evaluate_combo(panel, (0,))["covered"] == 2


def test_is_maintenance_reads_the_notice():
    assert fc.is_maintenance(b"<h1>LANL's HIV Databases website is under maintenance</h1>")
    assert not fc.is_maintenance(b"Antibody\tVirus\tIC50\n")
