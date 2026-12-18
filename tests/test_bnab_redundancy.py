"""Network-free tests for the strain-difficulty mechanism analysis in tools/."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import bnab_real_panel as br  # noqa: E402
import bnab_redundancy_mechanism as mech  # noqa: E402
from src import bnab_coverage as bc  # noqa: E402


def _panel(ic50) -> bc.Panel:
    ic50 = np.asarray(ic50, float)
    n_bnabs, n_strains = ic50.shape
    return bc.Panel([f"ab{i}" for i in range(n_bnabs)],
                    ["gp120 CD4bs"] * n_bnabs,
                    [f"s{i}" for i in range(n_strains)], ic50,
                    np.zeros((n_strains, 2), bool))


# ---------------------------------------------------------------- difficulty
def test_strain_difficulty_hand_derived():
    # strain 0: 1 of 2 measured fails; strain 1: 0 of 2; strain 2: 1 of 1;
    # strain 3: only one measured cell, below min_measured=2 -> undefined
    panel = _panel([[0.1, 0.1, 50, 0.1],
                    [50, 0.1, np.nan, np.nan]])
    d = mech.strain_difficulty(panel, min_measured=2)
    assert d[0] == pytest.approx(0.5)
    assert d[1] == pytest.approx(0.0)
    assert np.isnan(d[2])          # 1 measured < 2
    assert np.isnan(d[3])


def test_difficulty_strata_keep_order_and_mark_unknown():
    d = np.array([0.0, 0.1, 0.5, np.nan, 1.0])
    strata = mech.difficulty_strata(d, n_bins=2)
    assert strata[3] == -1
    assert strata[0] <= strata[1] <= strata[2] <= strata[4]
    assert set(strata[[0, 1, 2, 4]]) == {0, 1}


def test_constant_difficulty_is_one_stratum():
    strata = mech.difficulty_strata(np.full(5, 0.3), n_bins=4)
    assert len(set(strata)) == 1


# ------------------------------------------------------- stratified excess
def _independent_within_strata():
    # two strata of 100 strains each, hits independent within a stratum but
    # strain easiness differs between strata: every pair correlates through it
    rng = np.random.default_rng(0)
    ic50 = np.full((2, 200), 50.0)
    for s, (pa, pb) in enumerate(((0.8, 0.8), (0.2, 0.2))):
        cols = slice(100 * s, 100 * (s + 1))
        ic50[0, cols] = np.where(rng.random(100) < pa, 0.1, 50)
        ic50[1, cols] = np.where(rng.random(100) < pb, 0.1, 50)
    return _panel(ic50)


def test_stratification_removes_pure_difficulty_signal():
    panel = _independent_within_strata()
    measured = panel.measured()
    strata = np.repeat([0, 1], 100)
    raw = br.pair_excess(panel.ic50, measured, 0, 1, min_common=1)["excess"]
    strat = mech.stratified_excess(panel.ic50, measured, 0, 1, strata)
    # control: the toy really carries a difficulty-driven raw signal
    # (negative excess = hits concentrate on the same easy strains) ...
    assert raw < -0.05
    # ... and within strata the hits are independent, so it is removed
    assert abs(strat) < 0.05


def test_one_stratum_reproduces_the_raw_excess():
    panel = _panel([[0.1, 0.1, 50, 50],
                    [0.1, 50, 0.1, 50]])
    measured = panel.measured()
    raw = br.pair_excess(panel.ic50, measured, 0, 1, min_common=1)["excess"]
    strat = mech.stratified_excess(panel.ic50, measured, 0, 1,
                                   np.zeros(4, int))
    assert strat == pytest.approx(raw)


def test_stratified_detects_within_stratum_shared_escape():
    # in each stratum a and b hit exactly the same 1 of 2 strains:
    # union 0.5 vs independence 0.75 -> -0.25 per stratum
    panel = _panel([[0.1, 50, 0.1, 50],
                    [0.1, 50, 0.1, 50]])
    measured = panel.measured()
    strata = np.array([0, 0, 1, 1])
    assert mech.stratified_excess(panel.ic50, measured, 0, 1,
                                  strata) == pytest.approx(-0.25)


def test_cover_counts_only_strata_above_the_minimum():
    panel = _panel([[0.1, 0.1, 50, 50],
                    [0.1, 50, 0.1, 50]])
    measured = panel.measured()
    strata = np.array([0, 0, 1, 1])
    value, cover = mech.stratified_cover(panel.ic50, measured, 0, 1,
                                        strata, min_stratum=2)
    assert np.isfinite(value)
    assert cover == pytest.approx(1.0)
    value, cover = mech.stratified_cover(panel.ic50, measured, 0, 1,
                                        strata, min_stratum=3)
    assert np.isnan(value) and cover == 0.0


# ---------------------------------------------------------------- metadata
def test_subtype_codes_from_metadata(tmp_path):
    meta = tmp_path / "viruses.txt"
    meta.write_text("Virus name\tSubtype\ns0\tB\ns1\tC\ns2\tB\n")
    panel = _panel(np.full((1, 4), 50.0))
    codes = mech.subtype_codes(panel, str(meta))
    assert codes[0] == codes[2] != codes[1]
    assert codes[3] == -1  # s3 is absent from the file


def test_subtype_codes_missing_file_is_unknown(tmp_path):
    panel = _panel(np.full((1, 3), 50.0))
    assert (mech.subtype_codes(panel, str(tmp_path / "absent.txt")) == -1).all()


# ---------------------------------------------------------------- helpers
def test_swap_excess_replaces_the_measure_and_drops_nan():
    rows = [{"excess": 1.0, "excess_strat": 0.5},
            {"excess": 1.0, "excess_strat": np.nan}]
    out = mech.swap_excess(rows, "excess_strat")
    assert len(out) == 1 and out[0]["excess"] == 0.5
    assert rows[0]["excess"] == 1.0  # the input is not mutated


def test_near_clonal_on_toy_heavy_chains():
    seqs = {"a": "EVQLVESGGGLVQPGGSLRLSCAAS",
            "b": "EVQLVESGGGLVQPGGSLRLSCAAS",
            "c": "QVQLQQSGAELARPGASVKMSCKAS"}
    assert mech.near_clonal("a", "b", seqs)
    assert not mech.near_clonal("a", "c", seqs)
    assert not mech.near_clonal("a", "missing", seqs)


def test_class_table_averages_the_stratified_measure():
    rows = [{"a_class": "X", "b_class": "X", "excess_strat": -0.2},
            {"a_class": "X", "b_class": "X", "excess_strat": -0.4},
            {"a_class": "X", "b_class": "Y", "excess_strat": 0.1}]
    table = mech.class_table(rows)
    assert {r["class_a"] + "|" + r["class_b"]: r["mean_excess"] for r in table} == {
        "X|X": pytest.approx(-0.3), "X|Y": pytest.approx(0.1)}


# ------------------------------------------------------- strain-family null
def test_weighted_cover_uniform_weights_matches():
    panel = _panel([[0.1, 0.1, 50, 50],
                    [0.1, 50, 0.1, 50]])
    measured = panel.measured()
    strata = np.array([0, 0, 1, 1])
    plain = mech.stratified_excess(panel.ic50, measured, 0, 1, strata)
    weighted = mech.stratified_cover(panel.ic50, measured, 0, 1, strata,
                                     weights=np.ones(4))[0]
    assert weighted == pytest.approx(plain)


def test_family_weights_treat_each_family_as_one_unit():
    # family A: 3 identical strains, always hit; family B: 1 strain, never hit
    panel = _panel([[0.1, 0.1, 0.1, 50],
                    [0.1, 0.1, 0.1, 50]])
    measured = panel.measured()
    strata = np.zeros(4, int)
    plain = mech.stratified_excess(panel.ic50, measured, 0, 1, strata)
    weighted = mech.stratified_cover(panel.ic50, measured, 0, 1, strata,
                                     weights=np.array([1 / 3, 1 / 3, 1 / 3, 1.0]))[0]
    # uniform: b=0.75, union 0.75 vs independence 0.9375
    assert plain == pytest.approx(-0.1875)
    # one unit per family: both hit A only -> 0.5 vs 0.25
    assert weighted == pytest.approx(-0.25)


def test_family_ids_group_near_identical_sequences():
    seqs = {"s0": "EVQLVESGGGLVQPGG", "s1": "EVQLVESGGGLVQPGG",
            "s2": "AAAAAAAAAAAAAAAA"}
    ids = mech.family_ids(seqs, ["s0", "s1", "s2", "s3"], cut=0.9)
    assert ids[0] == ids[1]
    assert ids[2] != ids[0]
    assert ids[3] != ids[0] and ids[3] != ids[2]  # unsequenced: singleton


def test_regression_strain_mask_keeps_full_assay_eligibility():
    # bnAb 0 has 4 measured strains overall but only 1 under the mask; the
    # old code required 4 *within the mask* and silently dropped the pair
    panel = _panel([[0.1, 0.1, 50, 50, np.nan, np.nan],
                    [0.1, 50, 0.1, 50, 0.1, 0.1]])
    mask = np.zeros(6, bool)
    mask[0] = True
    rows = mech.pair_rows_stratified(panel, np.zeros(6, int), min_strains=4,
                                    min_common=1, strain_mask=mask)
    assert len(rows) == 1


def _pair(a, b, lo, hi, excess, same):
    return {"a": a, "b": b, "lo": lo, "hi": hi, "excess": excess, "same": same}


def test_perm_p_is_seeded_and_bounded():
    rows = [_pair(0, 1, 0.5, 0.5, -0.2, True),
            _pair(0, 2, 0.5, 0.5, 0.0, False),
            _pair(1, 2, 0.5, 0.5, 0.0, False)]
    labels = {0: "X", 1: "X", 2: "Y"}
    obs, p = mech.perm_p(rows, labels, permutations=50, seed=0)
    assert obs == pytest.approx(-0.2)
    assert 0 < p <= 1
    assert mech.perm_p(rows, labels, permutations=50, seed=0) == (obs, p)


# ------------------------------------------------ positional link
def test_alignment_codes_marks_gaps_unknown():
    codes, names = mech.alignment_codes({"s0": "AC-D", "s1": "AC#D", "s2": "ACGD"},
                                        ["s0", "s1", "s2", "s3"])
    assert names == ["s0", "s1", "s2"]
    assert codes[0, 2] == -1 and codes[1, 2] == -1  # gap and # are unknown
    assert codes[2, 2] >= 0
    assert codes[0, 0] == codes[1, 0] == codes[2, 0]
    assert codes[2, 2] != codes[0, 2]


def test_association_profile_hand_derived():
    # allele 0 -> resistant, allele 1 -> sensitive: R^2 = 1 at position 0
    codes = np.array([[0, 0], [0, 0], [1, 0], [1, 0]])
    resist = np.array([1, 1, 0, 0], bool)
    prof = mech.association_profile(resist, np.ones(4, bool), codes,
                                    min_n=2, min_allele=1)
    assert prof[0] == pytest.approx(1.0, abs=0.05)
    assert np.isnan(prof[1])              # constant position


def test_profile_corr_identical_is_one():
    x = np.array([0.1, 0.2, 0.3, 0.4] * 20)
    assert mech.profile_corr(x, x) == pytest.approx(1.0)
    assert np.isnan(mech.profile_corr(x, np.array([np.nan] * 80)))


def test_regression_absent_allele_does_not_nan_the_profile():
    # allele code 1 is absent among the measured strains; the old means
    # division produced NaN and silently dropped a perfectly informative site
    codes = np.array([[0], [0], [2], [2]])
    resist = np.array([0, 0, 1, 1], bool)
    prof = mech.association_profile(resist, np.ones(4, bool), codes,
                                    min_n=2, min_allele=1)
    assert np.isfinite(prof[0]) and prof[0] > 0.9


# ------------------------------------------------ epitope positive control
def test_hxb2_column_map_toy(tmp_path):
    ref = tmp_path / "hxb2.fasta"
    ref.write_text(">hxb2\nMKVTA\n")
    mapping = mech.hxb2_column_map({"s0": "MK-VTA"}, ["s0"], str(ref))
    assert mapping[0] == 1
    assert mapping[-1] == 5
    assert np.isnan(mapping[2])          # gap column carries no HxB2 residue
    known = mapping[np.isfinite(mapping)]
    assert np.all(np.diff(known) > 0)    # strictly increasing


def test_region_mask_uses_hxb2_coordinates():
    col = np.array([10.0, 300.0, 320.0, 400.0, 700.0])
    assert mech.region_mask(col, ("V3 loop",)).tolist() == [
        False, True, True, False, False]


def test_epitope_control_positive_control():
    # V3 class spikes at V3 columns, CD4bs at a CD4bs column: the diagonal
    # dominates while the off-diagonal stays empty
    col = np.array([10.0, 300.0, 320.0, 400.0, 380.0])
    profiles = {
        "V3 glycan": np.array([0.0, 0.9, 0.8, 0.1, 0.0]),
        "CD4bs": np.array([0.0, 0.1, 0.0, 0.9, 0.8]),
    }
    out = mech.epitope_control(profiles, col, top=2)
    assert out["epitope_control_V3 glycan_hits"] == 2
    assert out["epitope_control_CD4bs_hits"] == 2
    assert out["epitope_control_V3 glycan_offdiag"] == 0
    assert out["epitope_control_CD4bs_offdiag"] == 0


# ------------------------------------------------ tree-based null
def test_p_distance_matrix_hand_derived():
    codes = np.array([[0, 0, 0, 0],
                      [0, 0, 0, 1],
                      [1, 1, 1, 1],
                      [-1, 0, 0, 0]])
    dist = mech.p_distance_matrix(codes)
    assert dist[0, 1] == pytest.approx(0.25)
    assert dist[0, 2] == pytest.approx(1.0)
    # the gap in the fourth sequence is not a position
    assert dist[0, 3] == pytest.approx(0.0)
    assert np.array_equal(dist, dist.T)


def test_tree_clusters_group_near_identical():
    dist = np.array([[0.0, 0.01, 0.10, 1.0],
                     [0.01, 0.0, 0.10, 1.0],
                     [0.10, 0.10, 0.0, 1.0],
                     [1.0, 1.0, 1.0, 0.0]])
    clusters = mech.tree_clusters(dist, cuts=(0.05, 0.2, 1.5))
    assert len(set(clusters[0.05])) == 3
    assert len(set(clusters[0.2])) == 2
    assert len(set(clusters[1.5])) == 1


def test_group_weights_equalize_groups():
    groups = np.array([0, 0, 0, 1])
    weights = mech.group_weights(groups, np.ones(4, bool))
    assert weights.tolist() == pytest.approx([1 / 3, 1 / 3, 1 / 3, 1.0])
