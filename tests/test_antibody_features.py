"""Network-free tests for the antibody-sequence feature analysis in tools/."""
from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import antibody_features as af  # noqa: E402
from src import bnab_coverage as bc  # noqa: E402


def test_parse_sequences_matches_names_with_underscores(tmp_path):
    path = tmp_path / "h.fa"
    path.write_text(
        ">561_01_18__561_01_18_heavy_chain_variable_region_ImmDBID1\nQVQL\n"
        ">PGT121_MK123_PGT121_heavy_chain_variable_region_ImmDBID2\nEVQL\n")
    out = af.parse_sequences(str(path), "heavy", {"561_01_18", "PGT121"})
    assert out == {"561_01_18": "QVQL", "PGT121": "EVQL"}


def test_cdr_length_is_between_last_cys_and_motif():
    # last Cys before WGxG at index 3, motif starts at 8 -> 4 residues between
    assert af.cdr_length("AAACBBBBWGQG", re.compile(r"[FW]G.G")) == 4
    assert af.cdr_length("AAAWGQG", re.compile(r"[FW]G.G")) is None  # no Cys


def test_feature_table_breadth_and_missing_light():
    panel = bc.Panel(["A1", "A2"], ["gp120 CD4bs", "gp120 V3 // V3 glycan (V3g)"],
                     ["s0", "s1", "s2"],
                     np.array([[0.1, 50, 0.1], [50, 50, 0.1]]),
                     np.zeros((3, 2), bool))
    heavy = {"A1": "AAACBBBBWGQG"}
    rows = af.feature_table(panel, heavy, {})
    assert len(rows) == 1
    row = rows[0]
    assert row["bnab"] == "A1"
    assert row["breadth"] == 2 / 3       # neutralises s0 and s2 of three
    assert row["class"] == "CD4bs"
    assert row["vh_cdr3"] == 4
    assert row["vl_len"] is None


def test_dedupe_keeps_one_per_near_identical_cluster():
    rows = [{"bnab": "x"}, {"bnab": "x2"}, {"bnab": "y"}]
    seqs = {"x": "ACDEFGHIK", "x2": "ACDEFGHIK", "y": "WWWWWWWWW"}
    assert [r["bnab"] for r in af.dedupe_by_kmer(rows, seqs)] == ["x", "y"]
