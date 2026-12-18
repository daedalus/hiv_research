"""Network-free tests for the real CATNAP panel analysis in tools/."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import bnab_real_panel as br  # noqa: E402
from src import bnab_coverage as bc  # noqa: E402


def _toy_panel() -> bc.Panel:
    # 3 bnAbs x 6 strains: A1/A2 are class X, B1 is class Y
    ic50 = np.array([
        [0.1, 0.1, 0.1, 50, 50, 50],   # A1 hits s0-s2
        [0.1, 0.1, 50, 0.1, 50, 50],   # A2 hits s0, s1, s3
        [0.1, 50, 50, 0.1, 0.1, 50],   # B1 hits s0, s3, s4
    ])
    return bc.Panel(["A1", "A2", "B1"],
                    ["gp120 CD4bs", "gp120 CD4bs", "gp120 V3 // V3 glycan (V3g)"],
                    [f"s{i}" for i in range(6)], ic50,
                    np.zeros((6, 2), bool))


def _row(lo, hi, excess, same):
    return {"lo": lo, "hi": hi, "excess": excess, "same": same}


# ---------------------------------------------------------------- classes
@pytest.mark.parametrize("binding,expected", [
    ("gp120 CD4bs", "CD4bs"),
    ("gp120 V3 // V3 glycan (V3g)", "V3 glycan"),
    ("gp120 V2 // V2 glycan(V2g) // V2 apex", "V2 apex"),
    ("gp41 MPER (membrane proximal external region)", "MPER"),
    ("fusion peptide // near gp41-gp120 interface", "fusion/interface"),
    ("gp41 fusion domain", "fusion/interface"),
    ("gp120 CD4i CoRbs (Cluster C)", "CD4i"),
    ("gp120 V2-CD4bs", None),           # ambiguous: two classes match
    ("gp120 CD4bs;gp120 V3", None),      # multi-specific
    ("non-HIV: host CD4R", None),
    ("unknown", None),
])
def test_coarse_class(binding, expected):
    assert br.coarse_class(binding) == expected


# ---------------------------------------------------------------- pair excess
def test_pair_excess_exact():
    panel = _toy_panel()
    m = panel.measured()
    same = br.pair_excess(panel.ic50, m, 0, 1, min_common=1)
    # both hit 3/6; union 4/6; independence 0.75 -> -1/12
    assert same["excess"] == pytest.approx(-1 / 12)
    other = br.pair_excess(panel.ic50, m, 0, 2, min_common=1)
    assert other["excess"] == pytest.approx(1 / 12)


def test_pair_excess_strain_mask_restricts_the_comparison():
    # the same pair measured on half the strains: n follows the mask, and a
    # mask leaving no common strain returns None
    panel = _toy_panel()
    m = panel.measured()
    mask = np.zeros(6, bool)
    mask[:3] = True
    r = br.pair_excess(panel.ic50, m, 0, 1, min_common=1, strain_mask=mask)
    assert r["n"] == 3
    assert r["breadth_a"] == 1.0   # A1 hits all three masked strains
    assert br.pair_excess(panel.ic50, m, 0, 1, strain_mask=np.zeros(6, bool)) is None


def test_pair_excess_needs_common_strains():
    panel = _toy_panel()
    m = panel.measured()
    assert br.pair_excess(panel.ic50, m, 0, 1, min_common=7) is None


def test_pair_rows_labels_and_order():
    rows = br.pair_rows(_toy_panel(), min_strains=1, min_common=1)
    assert len(rows) == 3
    by = {(r["a_name"], r["b_name"]): r for r in rows}
    assert by[("A1", "A2")]["same"] and not by[("A1", "B1")]["same"]
    for r in rows:
        assert r["lo"] <= r["hi"]


# ---------------------------------------------------------------- contrast
def test_matched_contrast_exact():
    rows = [_row(0.5, 0.5, -0.2, True), _row(0.5, 0.5, 0.0, False)]
    assert br.matched_contrast(rows) == pytest.approx(-0.2)


def test_matched_contrast_respects_caliper():
    # the only different-class pair is too far in breadth: no match, no number
    rows = [_row(0.5, 0.5, -0.2, True), _row(0.9, 0.9, 0.0, False)]
    assert np.isnan(br.matched_contrast(rows))


def test_matched_contrast_identical_rows_is_zero():
    # control against itself: equal excess on both sides -> exactly 0
    rows = [_row(0.4, 0.6, 0.2, True), _row(0.4, 0.6, 0.2, False)]
    assert br.matched_contrast(rows) == 0.0


# ---------------------------------------------------------------- permutation
def test_permutation_null_is_seeded_and_finite():
    panel = _toy_panel()
    rows = br.pair_rows(panel, min_strains=1, min_common=1)
    labels = {r["a"]: r["a_class"] for r in rows}
    labels.update({r["b"]: r["b_class"] for r in rows})
    a = br.permutation_null(rows, labels, n_perm=25, seed=3)
    b = br.permutation_null(rows, labels, n_perm=25, seed=3)
    c = br.permutation_null(rows, labels, n_perm=25, seed=4)
    assert np.array_equal(a, b)
    assert not np.array_equal(a, c)
    assert np.isfinite(a).all()


# ---------------------------------------------------------------- out of sample
def test_split_strains_is_disjoint_and_seeded():
    train, test = br.split_strains(100, seed=0)
    assert not (train & test).any()
    assert train.sum() + test.sum() == 100
    assert test.sum() == 50
    assert np.array_equal(test, br.split_strains(100, seed=0)[1])
    assert not np.array_equal(test, br.split_strains(100, seed=1)[1])


def test_class_loo_prediction_excludes_itself():
    pairs = [{"a": 0, "b": 1, "e_train": v} for v in (0.1, 0.2, 0.3)]
    class_of = {0: "X", 1: "Y"}
    pred = br.class_loo_prediction(pairs, class_of, min_group=3)
    assert pred == pytest.approx([0.25, 0.2, 0.15])
    assert np.isnan(br.class_loo_prediction(pairs, class_of, min_group=4)).all()


def test_class_means_requires_a_group():
    pairs = [{"a": 0, "b": 1, "e_train": v} for v in (0.1, 0.3)]
    assert br.class_means(pairs, {0: "X", 1: "Y"}, min_group=2) == {
        "X|Y": pytest.approx(0.2)}
    assert br.class_means(pairs, {0: "X", 1: "Y"}, min_group=3) == {}


def test_class_sum_adds_the_three_pairs():
    means = {"X|Y": -0.1, "X|X": -0.2}
    assert br.class_sum((0, 1, 2), {0: "X", 1: "Y", 2: "X"},
                        means) == pytest.approx(-0.4)


def test_fit_scale_recovers_a_linear_relation():
    s = np.array([-1.0, -2.0, -3.0])
    assert br.fit_scale(s, 0.5 * s) == pytest.approx(0.5)
    with np.errstate(invalid="ignore"):
        assert np.isnan(br.fit_scale(np.zeros(3), s))


def test_hybrid_prefers_pair_specific_and_falls_back():
    out = br.hybrid_sums([1.0, np.nan, -0.3], [9.0, 9.0, 9.0])
    assert out == pytest.approx([1.0, 9.0, -0.3])
    # a triple of bnAbs never assayed together has no pair-specific entry
    assert br.fallback_pairs((0, 1, 2), {(0, 1): -0.1}) == 2
    assert br.fallback_pairs((0, 1), {(0, 1): -0.1}) == 0


def test_finite_sum_ignores_missing():
    assert br._finite_sum([1.0, np.nan, 2.0]) == 3.0
    assert np.isnan(br._finite_sum([np.nan, np.nan]))


def test_score_exact():
    out = br.score(np.array([1.0, 2.0, np.nan]), np.array([2.0, 2.0, 5.0]))
    assert out["n"] == 2
    assert out["mae"] == pytest.approx(0.5)
    assert out["rmse"] == pytest.approx(np.sqrt(0.5))


def test_shuffled_labels_preserves_the_multiset():
    labels = {0: "A", 1: "A", 2: "B", 3: "C"}
    out = br.shuffled_labels(labels, seed=0)
    assert set(out) == set(labels)
    assert sorted(out.values()) == sorted(labels.values())


def test_triple_rows_smoke():
    panel = _toy_panel()
    train, test = br.split_strains(6, seed=0)
    rows = br.triple_rows(panel, train, test, min_strains=1, min_common=1)
    assert len(rows) == 1
    assert rows[0]["members"] == (0, 1, 2)
    assert np.isfinite(rows[0]["excess_train"])
    assert np.isfinite(rows[0]["excess_test"])


def test_valance_classes_majority_and_ties(tmp_path):
    path = tmp_path / "valance.tsv"
    path.write_text("Antibody\tepitope\tVirus\n"
                    "A1\tGP120_CD4BS\tv1\n"
                    "A1\tGP120_CD4BS\tv2\n"
                    "A2\tGP120_V3\tv1\n"
                    "A2\tGP120_V3;GP120_GLYCANS\tv2\n"
                    "A3\tGP120_V2\tv1\n"
                    "A3\tGP120_V3\tv2\n")
    # A3 is a tie and is dropped; the unmapped glycan label is ignored
    assert br.valance_classes(str(path)) == {"A1": "CD4bs", "A2": "V3 glycan"}


def test_external_pair_scores_uses_only_unseen_pairs():
    fit = bc.Panel(["A1", "A2"], ["gp120 CD4bs", "gp120 CD4bs"],
                   [f"s{i}" for i in range(6)],
                   np.array([[0.1, 0.1, 0.1, 50, 50, 50],
                             [0.1, 0.1, 50, 0.1, 50, 50]]),
                   np.zeros((6, 2), bool))
    rows = br.pair_rows(_toy_panel(), min_strains=1, min_common=1)
    out = br.external_pair_scores(rows, fit, min_strains=1, min_common=1)
    # (A1, A2) is in the fit panel; (A1, B1) and (A2, B1) are unseen
    assert out["n"] == 2


def test_bnabs_out_scores_smoke():
    # a 3-bnAb panel is too small to be significant, but the split must stay
    # disjoint and the scoring must not crash on an empty test side
    panel = _toy_panel()
    rows = br.pair_rows(panel, min_strains=1, min_common=1)
    labels = {i: br.coarse_class(panel.classes[i]) for i in range(3)}
    out = br.bnabs_out_scores(panel, rows, labels, seed=0)
    assert out["n_train"] + out["n_test"] == 3
    assert out["n_train"] >= 1 and out["n_test"] >= 1
    assert set(out["pair"]) == {"breadth", "class", "shuffled"}


def test_jackknife_se_is_zero_for_constant_rows():
    # every pair has the same excess, so dropping any bnAb leaves contrast 0
    rows = [_row(0.5, 0.5, 0.2, True), _row(0.5, 0.5, 0.2, False)]
    rows = [dict(r, a=i, b=(i + 1) % 4) for i, r in enumerate(rows * 2)]
    mean, se = br.jackknife_contrast(rows, [0, 1, 2, 3])
    assert mean == 0.0 and se == pytest.approx(0.0)


# ---------------------------------------------------------------- split half
def test_split_half_is_reliable_on_disjoint_groups():
    # two groups of bnAbs with identical hits inside a group and disjoint
    # strains across groups: every pair's excess repeats almost exactly
    n = 2000
    pattern = np.arange(n) % 10          # 8 of 10 strains in each block
    ic50 = np.full((4, n), 50.0)
    for i in (0, 1):
        ic50[i, pattern < 8] = 0.1       # group X hits 80%, identical within group
    for i in (2, 3):
        ic50[i, pattern >= 8] = 0.1      # group Y hits the complementary 20%
    panel = bc.Panel(["a", "b", "c", "d"],
                     ["gp120 CD4bs", "gp120 CD4bs",
                      "gp120 V3 // V3 glycan (V3g)", "gp120 V3 // V3 glycan (V3g)"],
                     [f"s{i}" for i in range(n)], ic50, np.zeros((n, 2), bool))
    rows = br.pair_rows(panel, min_strains=1, min_common=1)
    out = br.split_half(panel, rows, seed=0)
    # positive reliability; the ordering inside each true-value cluster is
    # noise-limited, which is why the real-data pair-level value is ~0.46
    # while the class-pair means correlate at 0.976
    assert out["pair_spearman"] > 0.2
    assert out["n_pairs"] == 6
