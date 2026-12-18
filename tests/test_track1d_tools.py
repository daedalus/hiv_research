"""Tests for the Track 1d tools in tools/ (network-free).

Covers the pure functions of the two Track 1d tools:
- fi_clade_entropy: subtype-explained residue entropy and bucket percentiles;
- vrc01_structure_replication: PDB TITLE parsing.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import fi_clade_entropy as fce  # noqa: E402
import vrc01_structure_replication as rep  # noqa: E402


def test_column_explained_perfect_separation():
    # residues track the subtype exactly: within-subtype entropy is 0
    A = np.array(list("AABB")).reshape(-1, 1)
    subtypes = np.array(["X", "X", "Y", "Y"])
    explained, nvar = fce.column_explained(A, subtypes)
    assert np.isclose(explained[0], 1.0)
    assert nvar[0] == 2


def test_column_explained_no_structure():
    # both residues occur in both subtypes: H_within == H_total
    A = np.array(list("ABAB")).reshape(-1, 1)
    subtypes = np.array(["X", "X", "Y", "Y"])
    explained, _ = fce.column_explained(A, subtypes)
    assert np.isclose(explained[0], 0.0)


def test_column_explained_ignores_gaps():
    # after dropping gaps A sits only in X and B only in Y: full separation
    A = np.array(list("A-B-")).reshape(-1, 1)
    subtypes = np.array(["X", "X", "Y", "Y"])
    explained, nvar = fce.column_explained(A, subtypes)
    assert np.isclose(explained[0], 1.0)
    assert nvar[0] == 2


def test_percentiles_bucket_by_variant_count():
    explained = np.array([0.1, 0.2, 0.3, 0.5, np.nan])
    nvar = np.array([2, 2, 2, 3, 2])
    pct = fce.percentiles(explained, nvar)
    # nvar=2 bucket holds three finite values, nvar=3 one; the nan is skipped
    assert np.allclose(pct[:3], [1 / 6, 0.5, 5 / 6])
    assert pct[3] == 0.5
    assert np.isnan(pct[4])


def test_title_of_joins_title_records(tmp_path):
    p = tmp_path / "x.pdb"
    p.write_text("HEADER    X\nTITLE     CRYSTAL STRUCTURE OF\n"
                 "TITLE    2 SOMETHING\nATOM      1  N   ALA A   1\n")
    assert rep.title_of(str(p)) == "CRYSTAL STRUCTURE OF SOMETHING"
