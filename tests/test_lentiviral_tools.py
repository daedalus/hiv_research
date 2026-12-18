"""Tests for the visna-maedi/HIV tools in tools/ (network-free).

Covers the pure functions of the five visna tools and one regression test
per bug fixed this session:
- non-ACGT nucleotide records crashed six-frame translation;
- the S/T control in the sequon table reused the N frequency;
- protein input was six-frame translated as if it were nucleotide;
- the HIV Env fetch returned a single clonal block;
- the BH q-values were not made monotone.
"""
from __future__ import annotations

import json
import sys
import urllib.error
from pathlib import Path

import pytest
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import compare_vmv_hiv  # noqa: E402
import fetch_hiv_env_sequences  # noqa: E402
import fetch_vmv_sequences  # noqa: E402
import lentiviral_glycan_dnds as dnds  # noqa: E402
import vmv_glycan_constraint as glycan  # noqa: E402


PROTEIN = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ" * 4


def nt_for(protein):
    """One sense codon per residue, from the standard table."""
    forward = dnds.STANDARD.forward_table
    chosen = {}
    for codon, residue in forward.items():
        chosen.setdefault(residue, codon)
    return "".join(chosen[r] for r in protein)


# --- codon-level dN/dS primitives -------------------------------------------

def test_codon_sites_hand_derived():
    # TTT (Phe): only position 3 has a synonymous change (TTC), so S = 1/3.
    s, n = dnds.codon_sites("TTT")
    assert s == pytest.approx(1 / 3)
    assert n == pytest.approx(8 / 3)
    # CTG (Leu): position 3 is 4-fold, position 1 has 1/3 synonymous.
    s, n = dnds.codon_sites("CTG")
    assert s == pytest.approx(4 / 3)
    assert n == pytest.approx(5 / 3)


def test_path_diffs_single_change():
    assert dnds.path_diffs("TTT", "TTC") == (1.0, 0.0)   # Phe -> Phe
    assert dnds.path_diffs("TTT", "TTA") == (0.0, 1.0)   # Phe -> Leu


def test_path_diffs_averages_over_paths():
    # TTA (Leu) -> ATG (Met): paths differ in their step types.
    # TTA -> ATA (Ile, nonsyn) -> ATG (nonsyn): (0, 2)
    # TTA -> TTG (Leu, syn)    -> ATG (nonsyn): (1, 1)
    assert dnds.path_diffs("TTA", "ATG") == (0.5, 1.5)


def test_path_diffs_identical_and_stop_path():
    assert dnds.path_diffs("AAA", "AAA") == (0.0, 0.0)
    # the only path TAT (Tyr) -> TAG runs through a stop codon
    assert dnds.path_diffs("TAT", "TAG") is None


def test_ref_codons_from_cds():
    assert dnds.ref_codons_from_cds("ATGAAG", "MK") == ["ATG", "AAG"]


def test_ref_cds_mismatch_raises():
    with pytest.raises(SystemExit):
        dnds.ref_codons_from_cds("ATGAAG", "MM")


def test_regression_bh_qvalues_are_monotone():
    # raw BH values are 0.03, 0.045, 0.04 - the third is below the second,
    # so the non-monotone implementation returns 0.045 for b.
    q = dnds.bh_adjust({"a": 0.01, "b": 0.03, "c": 0.04})
    assert q["a"] == pytest.approx(0.03)
    assert q["b"] == pytest.approx(0.04)
    assert q["c"] == pytest.approx(0.04)
    assert q["a"] <= q["b"] <= q["c"]


def test_regression_empty_stratum_reports_zero_used():
    assert dnds.aggregate({}, [1, 2, 3])["used"] == 0


# --- Env mapping ------------------------------------------------------------

def test_env_map_recovers_frame_and_orientation():
    aligner = glycan.make_aligner()
    nt = nt_for(PROTEIN)
    plus = glycan.env_map(nt, PROTEIN, aligner, True)
    assert len(plus) == len(PROTEIN)
    assert all(plus[i][0] == PROTEIN[i] for i in plus)
    # a 7-base prefix shifts the frame but not the recovered residues
    shifted = glycan.env_map("ACGTACG" + nt, PROTEIN, aligner, True)
    assert sum(shifted[i][0] == PROTEIN[i] for i in shifted) == len(PROTEIN)
    # the reverse-complement copy is recovered through the six frames
    rc = str(Seq(nt).reverse_complement())
    minus = glycan.env_map(rc, PROTEIN, aligner, True)
    assert len(minus) == len(PROTEIN)
    assert all(minus[i][0] == PROTEIN[i] for i in minus)


def test_regression_protein_input_maps_directly():
    aligner = glycan.make_aligner()
    mapping = glycan.env_map(PROTEIN, PROTEIN, aligner, False)
    assert len(mapping) == len(PROTEIN)


def test_regression_non_acgt_record_translates():
    # a record with amino-acid letters used to raise TranslationError
    frames = list(glycan.frame_proteins("KEKACGTACGT"))
    assert frames
    assert frames[0][2].startswith("X")  # sanitised to N, translated to X


def test_cluster_drops_near_duplicates():
    base = {i: ("M", "ATG") for i in range(100)}
    maps = [("a", base), ("b", dict(base)),
            ("c", {i: ("K", "AAA") for i in range(100)})]
    assert [rid for rid, _ in dnds.cluster(maps)] == ["a", "c"]


# --- sequon co-preservation -------------------------------------------------

def test_sequon_preservation_math():
    ref = "NST"
    keep = [{0: "N", 1: "S", 2: "T"}] * 5 + [{0: "K", 1: "S", 2: "A"}] * 5
    maps = [(str(i), m) for i, m in enumerate(keep)]
    rows = glycan.sequon_rows(maps, ref)
    assert len(rows) == 1
    agg = glycan.aggregate(rows, 200, __import__("random").Random(0))
    assert agg["observed"] == pytest.approx(0.5)
    assert agg["expected_indep"] == pytest.approx(0.25)  # f_N 0.5 * f_ST 0.5
    assert agg["excess"] == pytest.approx(0.25)


def test_regression_st_control_uses_st_frequency():
    # ref N S A: position 0 is an N without S/T at +2, position 1 is an S
    # without N at -2. The old code recorded the N frequency for both, so
    # the S/T control came out ~0 instead of 1.
    ref = "NSA"
    maps = [(str(i), {0: "N", 1: "S"}) for i in range(10)]
    ctrl = glycan.controls(maps, ref)
    assert ctrl["N_not_sequon"] == [pytest.approx(1.0)]
    assert ctrl["ST_not_sequon"] == [pytest.approx(1.0)]


# --- protein comparison -----------------------------------------------------

def test_score_pair_identical_and_control():
    aligner = compare_vmv_hiv.make_aligner()
    score, ident, length = compare_vmv_hiv.score_pair(aligner, PROTEIN, PROTEIN)
    assert length == len(PROTEIN)
    assert ident == len(PROTEIN)
    # control: the oracle can fail - a composition-identical but reordered
    # copy must score lower than the self-alignment
    reordered = PROTEIN[1::2] + PROTEIN[0::2]
    assert compare_vmv_hiv.score_pair(aligner, PROTEIN, reordered)[0] < score


def test_cds_proteins_fasta(tmp_path):
    path = tmp_path / "p.fasta"
    path.write_text(">prot1\nMKV\n")
    assert compare_vmv_hiv.cds_proteins(path, "fasta") == {"prot1": "MKV"}


def test_cds_proteins_genbank(tmp_path):
    path = tmp_path / "mini.gb"
    path.write_text(
        "LOCUS       TEST                       9 bp    DNA     linear   "
        "VRL 01-JAN-2000\n"
        "DEFINITION  test record.\n"
        "ACCESSION   TEST\n"
        "VERSION     TEST.1\n"
        "KEYWORDS    .\n"
        "SOURCE      synthetic construct\n"
        "  ORGANISM  synthetic construct\n"
        "            other sequences; artificial sequences.\n"
        "FEATURES             Location/Qualifiers\n"
        "     CDS             1..9\n"
        "                     /gene=\"env\"\n"
        "                     /product=\"envelope glycoprotein\"\n"
        "                     /translation=\"MKV\"\n"
        "ORIGIN\n"
        "        1 atgaaagtg\n"
        "//\n")
    assert compare_vmv_hiv.cds_proteins(path, "genbank") == {
        "env:envelope": "MKV"}


# --- fetchers ---------------------------------------------------------------

def test_fetch_fails_clearly_offline(monkeypatch):
    def offline(*args, **kwargs):
        raise urllib.error.URLError("offline")

    monkeypatch.setattr(fetch_vmv_sequences.urllib.request, "urlopen", offline)
    with pytest.raises(SystemExit, match="unreachable"):
        fetch_vmv_sequences._request("esearch.fcgi", {})


def test_fetch_fails_on_http_error(monkeypatch):
    def http_error(*args, **kwargs):
        raise urllib.error.HTTPError("url", 500, "boom", None, None)

    monkeypatch.setattr(fetch_hiv_env_sequences.urllib.request, "urlopen",
                        http_error)
    with pytest.raises(SystemExit, match="HTTP 500"):
        fetch_hiv_env_sequences._request("efetch.fcgi", {})


def test_fetch_is_cached(tmp_path, monkeypatch):
    (tmp_path / "vmv_nuccore.fasta").write_text(">x\nACGT\n")

    def boom(*args, **kwargs):
        raise AssertionError("network used despite cache")

    monkeypatch.setattr(fetch_vmv_sequences, "_request", boom)
    monkeypatch.setattr(sys, "argv",
                        ["fetch_vmv_sequences.py", "--out-dir", str(tmp_path)])
    fetch_vmv_sequences.main()  # returns without any request


def test_selected_hiv_types():
    assert fetch_hiv_env_sequences.selected_types("1") == ["1"]
    assert fetch_hiv_env_sequences.selected_types("2") == ["2"]
    both = fetch_hiv_env_sequences.selected_types("both")
    assert sorted(both) == ["1", "2"]
    assert len(both) == len(set(both))  # no type fetched twice


def test_hiv_type_configs_are_distinct():
    types = fetch_hiv_env_sequences.HIV_TYPES
    assert types["1"]["taxid"] != types["2"]["taxid"]
    assert types["1"]["prefix"] != types["2"]["prefix"]
    assert types["1"]["ref"] != types["2"]["ref"]


def test_hiv_inputs_reads_named_type(tmp_path):
    gb = tmp_path / "mini.gb"
    gb.write_text(
        "LOCUS       TEST                       9 bp    DNA     linear   "
        "VRL 01-JAN-2000\n"
        "DEFINITION  test record.\n"
        "ACCESSION   TEST\n"
        "VERSION     TEST.1\n"
        "KEYWORDS    .\n"
        "SOURCE      synthetic construct\n"
        "  ORGANISM  synthetic construct\n"
        "            other sequences; artificial sequences.\n"
        "FEATURES             Location/Qualifiers\n"
        "     CDS             1..9\n"
        "                     /gene=\"env\"\n"
        "                     /product=\"envelope glycoprotein\"\n"
        "                     /translation=\"MKV\"\n"
        "ORIGIN\n"
        "        1 atgaaagtg\n"
        "//\n")
    (tmp_path / "hiv2_env_nuccore.fasta").write_text(">x\nATGAAAGTG\n")
    ref, cds, records = dnds.hiv_inputs("hiv2", gb, str(tmp_path))
    assert ref == "MKV"
    assert cds == "ATGAAAGTG"
    assert records == [("x", "ATGAAAGTG")]


def test_regression_hiv2_env_without_gene_qualifier(tmp_path):
    # NC_001722 labels Env by product only ("env polyprotein"), no /gene;
    # the extractor used to skip it and return ref=None.
    gb = tmp_path / "hiv2.gb"
    gb.write_text(
        "LOCUS       TEST                       9 bp    DNA     linear   "
        "VRL 01-JAN-2000\n"
        "DEFINITION  test record.\n"
        "ACCESSION   TEST\n"
        "VERSION     TEST.1\n"
        "KEYWORDS    .\n"
        "SOURCE      synthetic construct\n"
        "  ORGANISM  synthetic construct\n"
        "            other sequences; artificial sequences.\n"
        "FEATURES             Location/Qualifiers\n"
        "     CDS             1..9\n"
        "                     /product=\"env polyprotein\"\n"
        "                     /translation=\"MKV\"\n"
        "ORIGIN\n"
        "        1 atgaaagtg\n"
        "//\n")
    (tmp_path / "hiv2_env_nuccore.fasta").write_text(">x\nATGAAAGTG\n")
    ref, cds, _ = dnds.hiv_inputs("hiv2", gb, str(tmp_path))
    assert ref == "MKV"
    assert cds == "ATGAAAGTG"


def test_regression_spread_sampling_avoids_clonal_block(monkeypatch):
    def fake(endpoint, params):
        if params["retmax"] == 0:
            return json.dumps({"esearchresult": {"count": "1000",
                                                "idlist": []}})
        start = params["retstart"]
        return json.dumps({"esearchresult": {
            "idlist": [str(start + i) for i in range(params["retmax"])]}})

    monkeypatch.setattr(fetch_hiv_env_sequences, "_request", fake)
    ids = {int(i) for i in fetch_hiv_env_sequences.spread_ids({}, "term", 100, 5)}
    # the old code kept the first 100 ids (one block); the spread sample
    # must reach the far end of the result set
    assert max(ids) >= 800
    assert len({i // 100 for i in ids}) >= 5


def test_hiv2_ref_reads_env_polyprotein_without_gene(tmp_path):
    # NC_001722 annotates Env by product only; the tool used to require /gene
    gb = tmp_path / "hiv2.gb"
    gb.write_text(
        "LOCUS       TEST                       9 bp    DNA     linear   "
        "VRL 01-JAN-2000\n"
        "DEFINITION  test record.\n"
        "ACCESSION   TEST\n"
        "VERSION     TEST.1\n"
        "KEYWORDS    .\n"
        "SOURCE      synthetic construct\n"
        "  ORGANISM  synthetic construct\n"
        "            other sequences; artificial sequences.\n"
        "FEATURES             Location/Qualifiers\n"
        "     CDS             1..9\n"
        "                     /product=\"env polyprotein\"\n"
        "                     /translation=\"MKV\"\n"
        "ORIGIN\n"
        "        1 atgaaagtg\n"
        "//\n")
    assert glycan.hiv2_ref(str(gb)) == "MKV"
    empty = tmp_path / "empty.gb"
    empty.write_text("")
    with pytest.raises(SystemExit):
        glycan.hiv2_ref(str(empty))
