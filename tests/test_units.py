"""Fast, network-free unit tests for the research tracks and the entry point.

Run from the project root:  pytest -q
"""
from __future__ import annotations

import numpy as np
import pytest

from src import bnab_coverage as bc
from src import env_conservation as ec
from src import env_vulnerability as ev
from src import escape_validation as esv
from src import main as cli
from src import reservoir_model as rm
from src import stratified_model as sm
from src import vulnerability_model as vm
from src.lib import align, dms, env, modeling, stats


# ---------------------------------------------------------------- Track 1
def test_region_of_known_sites():
    assert "V2 apex" in env.region_of(170)
    assert "MPER (gp41)" in env.region_of(670)
    assert env.region_of(50) == "gp120" or env.region_of(50) == "other"


def test_map_to_reference_identity():
    aligner = align.make_aligner()
    ref = "MKTAYIAKQRQISFVKSHFSRQ"
    m = align.map_to_reference(aligner, ref, ref)
    assert set(m) == set(range(len(ref)))
    assert all(m[i] == ref[i] for i in range(len(ref)))


def test_map_to_reference_with_insertion():
    aligner = align.make_aligner()
    ref = "MKTAYIAKQRQISFVKSHFSRQ"
    query = "MKTAYIAKQRQQISFVKSHFSRQ"  # one extra Q
    m = align.map_to_reference(aligner, ref, query)
    # every reference position should be mapped, none lost
    assert len(m) == len(ref)


def test_sanitize_replaces_unknown():
    assert align.sanitize("MKTAUJ") == "MKTAXX"


def test_summarize_shapes():
    stats_ = [env.PositionStat(1, "M", 10, 1.0, 0.0, "V1/V2 loop"),
              env.PositionStat(2, "K", 10, 0.5, 1.0, "V1/V2 loop")]
    s = ec.summarize(stats_)
    assert s["V1/V2 loop"]["n_positions"] == 2
    assert abs(s["V1/V2 loop"]["mean_frac_identical"] - 0.75) < 1e-9


# ---------------------------------------------------------------- Track 2
def test_integrate_is_finite():
    P = rm.Params()
    t, Y = rm.integrate([1e6, 0.0, 0.0, 50.0], P, 0, 50, n=50)
    assert np.all(np.isfinite(Y))
    assert Y.shape[0] == 4


def test_scenario_keys_and_monotone_reservoir():
    sc = rm.Scenario("x", "y", {"edit": 0.02})
    r = rm.run_scenario(sc)
    for k in ("reservoir_on_ART", "reservoir_after_cure", "rebound_day_after_ATI"):
        assert k in r
    # editing should not increase the reservoir vs. ART alone
    base = rm.run_scenario(rm.Scenario("base", "", {}))
    assert r["reservoir_after_cure"] <= base["reservoir_after_cure"] + 1e-9


# ---------------------------------------------------------------- Track 3
def _toy_panel():
    # 2 classes, 4 strains, 4 bnAbs
    ic50 = np.array([
        [0.1, 0.1, 50, 50],   # A1 (class X)
        [0.1, 0.1, 50, 50],   # A2 (class X)
        [0.1, 50, 0.1, 0.1],  # B1 (class Y): overlaps A1 on strain 0
        [50, 50, 0.1, 0.1],   # B2 (class Y)
    ])
    return bc.Panel(["A1", "A2", "B1", "B2"], ["X", "X", "Y", "Y"],
                    [f"s{i}" for i in range(4)], ic50,
                    np.zeros((4, 2), bool))


def test_coverage_and_resilience():
    p = _toy_panel()
    single = bc.evaluate_combo(p, (0,))
    assert abs(single["coverage"] - 0.5) < 1e-9
    assert single["escape_resilience"] == 0.0  # single bnAb is fully fragile
    # same-class pair does not help resilience
    same = bc.evaluate_combo(p, (0, 1))
    assert same["escape_resilience"] == 0.0
    # cross-class pair covers everything; only the overlapping strain 0 is
    # resilient (covered by both X and Y), the other three are single-class.
    cross = bc.evaluate_combo(p, (0, 2))
    assert abs(cross["coverage"] - 1.0) < 1e-9
    assert abs(cross["escape_resilience"] - 0.25) < 1e-9


def test_synth_panel_shape_and_determinism():
    a = bc.synth_panel(seed=1, n_strains=20)
    b = bc.synth_panel(seed=1, n_strains=20)
    assert a.ic50.shape == (20, 20)
    assert np.allclose(a.ic50, b.ic50)


# ---------------------------------------------------------------- Track 1b
def test_map_struct_to_ref_identity():
    ref = "MKTAYIAKQRQISFVKSHFSRQ"
    m = align.map_struct_to_ref(ref, ref)
    assert [m[i] for i in range(len(ref))] == list(range(len(ref)))


def test_cluster_sequences_separates_families():
    # two families of 5 identical rows each, families differ everywhere
    fam1 = np.tile(np.arange(20), (5, 1))
    fam2 = np.tile(np.arange(20)[::-1], (5, 1))
    M = np.vstack([fam1, fam2]).astype(np.int16)
    labels = ev.cluster_sequences(M, cut=0.25)
    assert len(set(labels[:5])) == 1
    assert len(set(labels[5:])) == 1
    assert labels[0] != labels[5]


def test_build_profiles_shape():
    ref = "MKTAYIAKQRQISFVKSHFSRQ"
    M = ev.build_profiles(ref, [ref, ref])
    assert M.shape == (2, len(ref))
    assert (M[0] == M[1]).all()


# ---------------------------------------------------------------- Track 1c
def test_auc_perfect_and_reversed():
    y = np.array([1, 1, 0, 0])
    assert stats.rank_auc(np.array([3.0, 2.0, 1.0, 0.0]), y) == 1.0
    assert stats.rank_auc(np.array([0.0, 1.0, 2.0, 3.0]), y) == 0.0


def test_env_chain_map_accepts_env_and_rejects_other():
    ref = "MKTAYIAKQRQISFVKSHFSRQDILDLWIYHTQGYFPQ" * 5  # 200 aa
    m = align.env_chain_map(ref, ref)
    assert m is not None and len(m) == len(ref)
    other = "W" * 200
    assert align.env_chain_map(ref, other) is None


# ---------------------------------------------------------------- Track 1d
def test_parse_hxb2():
    assert esv.parse_hxb2("459_G") == 459
    assert esv.parse_hxb2("414A_I") == 414
    assert esv.parse_hxb2("@") is None


def test_bh_qvalues_bounds_and_monotone():
    p = np.array([0.001, 0.01, 0.2, 0.9, 1.0])
    q = stats.bh_qvalues(p)
    assert np.all(q >= p - 1e-12)
    assert np.all(q <= 1.0 + 1e-12)
    assert (np.diff(q[np.argsort(p)]) >= -1e-12).all()


def test_evaluate_perfect_ranking():
    import pandas as pd
    uni = pd.DataFrame({"hxb2_pos": [1, 2, 3, 4], "score": [0.9, 0.8, 0.2, 0.1]})
    assert esv.evaluate(uni, {1, 2}, "score") == 1.0
    assert esv.evaluate(uni, {3, 4}, "score") == 0.0


# ---------------------------------------------------------------- Track 1e
def test_numbering_parses_insertion_codes(tmp_path):
    import pandas as pd
    p = tmp_path / "n.csv"
    pd.DataFrame({"sequential_site": [1, 2, 3],
                  "reference_site": ["4", "4a", "10"],
                  "reference_wt": ["A", "A", "K"],
                  "region": ["gp120", "gp120", "gp41"]}).to_csv(p, index=False)
    out = dms.numbering(str(p))
    assert list(out["hxb2_pos"]) == [4, 4, 10]


# ---------------------------------------------------------------- Track 1f
def test_rank_auc_perfect_reversed_ties():
    assert stats.rank_auc(np.array([3, 2, 1, 0]), np.array([1, 1, 0, 0])) == 1.0
    assert stats.rank_auc(np.array([0, 1, 2, 3]), np.array([1, 1, 0, 0])) == 0.0
    assert stats.rank_auc(np.ones(4), np.array([1, 1, 0, 0])) == 0.5


def test_stratified_rank_orders_within_stratum():
    exposure = np.array([0, 0, 0, 0, 10, 10, 10, 10])
    robust = np.array([1, 2, 3, 4, 1, 2, 3, 4.0])
    s = sm.stratified_rank(robust, exposure, n_strata=2)
    assert (np.diff(s[:4]) > 0).all()
    assert (np.diff(s[4:]) > 0).all()
    assert s[3] > s[4]  # best of low-exposure stratum beats worst of high


def test_exposure_residual_orthogonal():
    rng = np.random.default_rng(0)
    x = rng.normal(size=100)
    r = rng.normal(size=100)
    res = sm.exposure_residual(r, x)
    assert abs(np.dot(res, x - x.mean())) < 1e-8


def test_fit_logistic_separable():
    X = np.array([[-2.0], [-1.0], [1.0], [2.0]])
    y = np.array([0, 0, 1, 1])
    w = modeling.fit_logistic(X, y, l2=0.1)
    p = modeling.predict_logistic(w, X)
    assert (p[:2] < 0.5).all() and (p[2:] > 0.5).all()


def test_fit_logistic_no_oracle_on_random_labels():
    rng = np.random.default_rng(1)
    X = rng.normal(size=(60, 2))
    y = rng.integers(0, 2, 60)
    p = modeling.predict_logistic(modeling.fit_logistic(X, y), X)
    assert ((p > 0.5) == y).mean() < 0.9


def test_antibody_labels_top_quartile():
    import pandas as pd
    s = pd.Series([1, 2, 3, 4, 5, 6, 7, 8.0])
    mask, y = modeling.antibody_labels(s)
    assert mask.all()
    assert list(y) == [0] * 6 + [1] * 2


def test_regression_constant_exposure_stratum():
    # all-equal exposure makes qcut collapse to one bin; must stay finite
    s = sm.stratified_rank(np.arange(6.0), np.zeros(6))
    assert np.all(np.isfinite(s))


# ---------------------------------------------------------------- Track 1g
def test_parse_positions_variants():
    assert dms.parse_positions("V245L,G123A") == [245, 123]
    assert dms.parse_positions("V245L") == [245]
    assert dms.parse_positions("") == []
    assert dms.parse_positions("nan") == []


def test_antibody_from_path():
    p = "x/B-231011-rescue_6_ultra-10-1074-2/B-231011-rescue_6_ultra-10-1074-10.0-2_prob_escape.csv"
    assert dms.antibody_from_path(p) == "10-1074"
    p2 = "x/B-241206-rescue_8-PGT128-1/B-241206-rescue_8-PGT128-9.0-1_prob_escape.csv"
    assert dms.antibody_from_path(p2) == "PGT128"


def test_bootstrap_ci_degenerate_and_empty():
    lo, hi = stats.bootstrap_ci([0.7, 0.7, 0.7])
    assert np.isclose(lo, 0.7) and np.isclose(hi, 0.7)
    lo, hi = stats.bootstrap_ci([])
    assert np.isnan(lo) and np.isnan(hi)


def test_bootstrap_ci_brackets_mean():
    rng = np.random.default_rng(3)
    vals = rng.uniform(0.4, 0.9, size=20)
    lo, hi = stats.bootstrap_ci(vals, n_boot=500, seed=3)
    assert lo <= vals.mean() <= hi
    assert lo < hi


def test_bootstrap_ci_ignores_nan():
    lo, hi = stats.bootstrap_ci([0.5, np.nan, 0.5, 0.5])
    assert lo == hi == 0.5


def test_feature_matrix_columns():
    import pandas as pd
    U = pd.DataFrame({"rel_sasa": [0.1, 0.5], "median_effect": [-2.0, 0.5]})
    X = vm.feature_matrix(U)
    assert X.shape == (2, 2)
    assert np.allclose(X[:, 0], [0.1, 0.5])


# ---------------------------------------------------------------- Entry point
def test_cli_every_track_has_a_subcommand():
    parser = cli.build_parser()
    for track in cli.HELP:
        assert parser.parse_args([track]).track == track


def test_cli_forwards_track_options():
    parser = cli.build_parser()
    a = parser.parse_args(["env_conservation", "--n", "5", "--offline"])
    assert (a.n, a.offline) == (5, True)
    d = parser.parse_args(["env_conservation"])
    assert (d.n, d.offline) == (150, False)
    v = parser.parse_args(["validate_epitopes", "--n-structures", "3"])
    assert v.n_structures == 3


def test_cli_rejects_unknown_track():
    with pytest.raises(SystemExit):
        cli.build_parser().parse_args(["not_a_track"])


def test_cli_dispatches_without_options(monkeypatch):
    calls = {}
    monkeypatch.setattr(bc, "run", lambda **kw: calls.update(kw))
    cli.main(["bnab_coverage"])
    assert calls == {}


def test_cli_dispatch_forwards_options(monkeypatch):
    calls = {}
    monkeypatch.setattr(ec, "run", lambda **kw: calls.update(kw))
    cli.main(["env_conservation", "--n", "5", "--offline"])
    assert calls == {"n": 5, "offline": True}
