"""Tests for tools/vmv_orf_colinearity.py (pure functions, no data files)."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import ExactPosition, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import vmv_orf_colinearity as vc  # noqa: E402


def _cds(start: int, end: int, gene: str) -> SeqFeature:
    return SeqFeature(SimpleLocation(ExactPosition(start), ExactPosition(end)),
                      type="CDS", qualifiers={"gene": [gene]})


def _toy_record(seq: str, genes: dict[str, tuple[int, int]]) -> SeqRecord:
    return SeqRecord(Seq(seq), id="toy",
                     features=[_cds(a, b, g) for g, (a, b) in genes.items()])


def test_find_orfs_reports_forward_orf():
    seq = "ATG" + "AAA" * 20 + "TAA"
    orfs = vc.find_orfs(seq, min_aa=10)
    forward = [o for o in orfs if o["strand"] == 1 and o["start"] == 0]
    assert len(forward) == 1
    assert forward[0]["aa"] == 22 and forward[0]["end"] == len(seq)


def test_find_orfs_min_length_filters():
    # a 6-aa ORF survives min_aa=6 but not min_aa=7
    seq = "ATG" + "AAA" * 4 + "TAA"
    assert any(o["start"] == 0 for o in vc.find_orfs(seq, min_aa=6))
    assert not any(o["start"] == 0 for o in vc.find_orfs(seq, min_aa=7))


def test_normalised_position_endpoints():
    assert vc.normalised(0, 100, 300) == pytest.approx(-0.5)
    assert vc.normalised(200, 100, 300) == pytest.approx(0.5)


def test_colinearity_nearest_gene_is_not_trivially_vpr():
    # one long ORF at norm -0.136: tat sits at -0.14, vpr at -0.6
    seq = "ATG" + "AAA" * 60 + "TAA"
    rec = _toy_record(seq, {"vif": (0, 12), "env": (100, len(seq))})
    hiv = {"vpr": 40, "tat": 86, "rev": 120, "vpu": 130}
    rows = vc.colinearity_rows(rec, hiv, (100, 200))
    assert len(rows) == 1
    assert rows[0]["nearest_hiv_gene"] == "tat"
    assert rows[0]["distance"] == pytest.approx(0.0, abs=0.01)


def test_cds_bounds_missing_gene_raises():
    rec = _toy_record("ATGAAATAA", {"vif": (0, 9)})
    with pytest.raises(KeyError):
        vc.cds_bounds(rec, "env")
