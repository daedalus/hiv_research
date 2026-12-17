"""Fast, network-free unit tests for the research tracks and the entry point.

Run from the project root:  pytest -q
"""
from __future__ import annotations

import numpy as np
import pytest
from scipy.stats import chi2, fisher_exact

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


def test_spearman_bounds_ties_and_constant():
    assert stats.spearman([1, 2, 3], [1, 2, 3]) == pytest.approx(1.0)
    assert stats.spearman([1, 2, 3], [3, 2, 1]) == pytest.approx(-1.0)
    # ties are averaged ranks, so a tied vector can still correlate
    assert stats.spearman([1, 1, 2, 2], [1, 2, 3, 4]) == pytest.approx(0.894427, rel=1e-5)
    # a constant vector has no ranking: report nan, not a fake number
    assert np.isnan(stats.spearman([1, 1, 1], [1, 2, 3]))


def test_run_scenario_accepts_perturbed_params():
    # faster latent-cell death lowers the reservoir at the untreated set point
    # (L* ~ alpha*inf/(deltaL + r)), so less reservoir survives the cure phase
    high_decay = rm.Params(deltaL=rm.Params().deltaL * 4)
    base = rm.run_scenario(rm.Scenario("x", "", {}))
    fast = rm.run_scenario(rm.Scenario("x", "", {}), base=high_decay)
    assert fast["reservoir_after_cure"] < base["reservoir_after_cure"]


def test_sweep_shape_and_baseline_control():
    rows = rm.sensitivity_sweep()
    assert len(rows) == len(rm.SWEEP_PARAMS) * len(rm.SWEEP_FOLDS) * len(rm.SCENARIOS)
    # the fold-1.0 rows must reproduce the plain run exactly (control on itself)
    for row in (r for r in rows if r["fold"] == 1.0):
        sc = next(s for s in rm.SCENARIOS if s.name == row["scenario"])
        ref = rm.run_scenario(sc)
        assert row["log10_reduction"] == pytest.approx(
            ref["reservoir_log10_reduction_vs_ART"])
        assert row["rebound_day"] == pytest.approx(ref["rebound_day_after_ATI"])


def test_rank_stability_baseline_is_identity():
    stability = rm.rank_stability(rm.sensitivity_sweep())
    assert len(stability) == len(rm.SWEEP_PARAMS) * len(rm.SWEEP_FOLDS)
    # control against itself: the baseline fold ranks identically -> rho = 1
    for row in (r for r in stability if r["fold"] == 1.0):
        assert row["spearman"] == pytest.approx(1.0)


def test_rank_stability_sees_a_flip():
    # synthetic: at fold 4 the two scenarios swap order -> rho = -1
    rows = [{"parameter": "p", "fold": 1.0, "scenario": "a", "log10_reduction": 2.0},
            {"parameter": "p", "fold": 1.0, "scenario": "b", "log10_reduction": 1.0},
            {"parameter": "p", "fold": 4.0, "scenario": "a", "log10_reduction": 1.0},
            {"parameter": "p", "fold": 4.0, "scenario": "b", "log10_reduction": 2.0}]
    out = {(r["parameter"], r["fold"]): r["spearman"] for r in rm.rank_stability(rows)}
    assert out[("p", 4.0)] == pytest.approx(-1.0)


def test_extinction_zero_reservoir_is_certain():
    out = rm.stochastic_extinction(rm.Params(art=rm.ART_BLOCK), (1e6, 0.0, 0.0),
                                   days=100, n_rep=20, seed=0)
    assert out["p_extinct"] == 1.0
    # adversarial: no replicates is a caller bug, not an empty result
    with pytest.raises(ValueError):
        rm.stochastic_extinction(rm.Params(), (1e6, 1.0, 0.0), days=10, n_rep=0)


def test_extinction_strong_edit_is_certain():
    # excision so fast every latent cell dies long before the horizon
    out = rm.stochastic_extinction(rm.Params(art=rm.ART_BLOCK, edit=1.0),
                                   (1e6, 50.0, 0.0), days=100, n_rep=20, seed=0)
    assert out["p_extinct"] == 1.0


def test_extinction_without_loss_is_impossible():
    # art fully blocks infection, no death/reactivation/editing -> nothing can die
    P = rm.Params(art=1.0, deltaL=0.0, edit=0.0, r=0.0)
    out = rm.stochastic_extinction(P, (1e6, 5.0, 0.0), days=50, n_rep=5, seed=0)
    assert out["p_extinct"] == 0.0


def test_extinction_seeded_reproducible_and_seed_dependent():
    P = rm.Params(art=rm.ART_BLOCK)
    a = rm.stochastic_extinction(P, (1e6, 30.0, 0.0), days=200, n_rep=50, seed=1)
    b = rm.stochastic_extinction(P, (1e6, 30.0, 0.0), days=200, n_rep=50, seed=1)
    c = rm.stochastic_extinction(P, (1e6, 30.0, 0.0), days=200, n_rep=50, seed=2)
    # same seed -> identical result; nan-safe because the median can be nan
    def same(x, y):
        return (np.isnan(x) and np.isnan(y)) or x == y
    assert all(same(a[k], b[k]) for k in a)
    # different seed -> different stream
    assert a["mean_latent_end"] != c["mean_latent_end"]


def test_extinction_mean_matches_reduced_ode():
    # control against itself: for this linear process the SSA mean follows the ODE
    P = rm.Params(art=rm.ART_BLOCK)
    out = rm.stochastic_extinction(P, (1e6, 30.0, 0.0), days=100, n_rep=400, seed=3)
    _, Y = rm.integrate_reduced(np.array([1e6, 30.0, 0.0]), P, 0, 100, n=100)
    assert np.isclose(out["mean_latent_end"], Y[1, -1], rtol=0.25)


def test_extinction_table_covers_scenarios():
    rows = rm.extinction_table(n_rep=20, seed=0)
    assert {r["scenario"] for r in rows} == {sc.name for sc in rm.SCENARIOS}
    for r in rows:
        assert 0.0 <= r["p_extinct"] <= 1.0


def test_ab_kill_calibrated_to_trial():
    # mogamulizumab phase 3 (Sato 2024): proviral load -59.39% over the
    # 24-week double-blind period; calibrate exponential killing to that.
    assert rm.AB_KILL_WINDOW_DAYS == 168.0
    expected = -np.log(1.0 - 0.5939) / rm.AB_KILL_WINDOW_DAYS
    assert rm.AB_KILL == pytest.approx(expected)


def test_ab_kill_zero_is_baseline():
    # control against itself: the knob at 0 must change nothing
    base = rm.run_scenario(rm.Scenario("base", "", {}))
    zero = rm.run_scenario(rm.Scenario("zero", "", {"ab_kill": 0.0}))
    assert zero["reservoir_after_cure"] == base["reservoir_after_cure"]
    assert zero["rebound_day_after_ATI"] == base["rebound_day_after_ATI"]


def test_antibody_clears_i_but_not_the_latent_reservoir():
    # Measured 2026-12-17: ADCC calibrated to the mogamulizumab trial adds
    # ~5.4e-3/day to an I death rate already ~1/day. Under ART the reservoir is
    # set by its own slow decay and reactivation, not de novo infection, so even
    # 1000x the calibrated rate leaves L unchanged: killing I cannot substitute
    # for an L-directed cure.
    base = rm.run_scenario(rm.Scenario("base", "", {}))
    ab = rm.run_scenario(rm.Scenario("ab", "", {"ab_kill": rm.AB_KILL}))
    strong = rm.run_scenario(rm.Scenario("strong", "", {"ab_kill": 1000 * rm.AB_KILL}))
    for r in (ab, strong):
        assert abs(r["reservoir_log10_reduction_vs_ART"]
                   - base["reservoir_log10_reduction_vs_ART"]) < 0.01
    # but the knob IS wired in the ODE: I during the cure phase is much lower
    assert strong["_phaseC"][1][2, -1] < 0.5 * base["_phaseC"][1][2, -1]


def test_ab_kill_wired_into_ssa():
    # I is the only compartment: fast antibody killing must cure it
    out = rm.stochastic_extinction(
        rm.Params(art=1.0, ab_kill=1.0, deltaI=0.0, r=0.0),
        (1e6, 0.0, 1.0), days=20, n_rep=10, seed=0)
    assert out["p_extinct"] == 1.0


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


# ---------------------------------------------------------------- CMH
def test_cmh_pure_confounding_is_null():
    # every stratum has odds ratio 1, yet the pooled table is strongly
    # associated because exposure and outcome prevalences differ across
    # strata - exactly the clade-confounding story.
    a = np.array([1, 81]); b = np.array([9, 9])
    c = np.array([9, 9]); d = np.array([81, 1])
    stat, p, _ = stats.cmh_test(a, b, c, d)
    assert stat == 0.0 and p == 1.0
    assert fisher_exact([[82, 18], [18, 82]])[1] < 1e-10


def test_cmh_hand_formula_and_direction():
    # two identical strata [[8,2],[2,8]]: per stratum delta = 8 - 10*10/20 = 3,
    # variance = 10*10*10*10/(20^2*19) = 25/19, so stat = (2*3)^2 / (2*25/19)
    a = np.array([8, 8]); b = np.array([2, 2])
    c = np.array([2, 2]); d = np.array([8, 8])
    stat, p, sign = stats.cmh_test(a, b, c, d)
    expected = 36 / (2 * 25 / 19)
    assert np.isclose(stat, expected)
    assert np.isclose(p, chi2.sf(expected, 1))
    assert sign == 1
    # swapping cases and controls flips the direction, not the statistic
    stat2, _, sign2 = stats.cmh_test(c, d, a, b)
    assert np.isclose(stat2, stat) and sign2 == -1


def test_cmh_degenerate_inputs():
    assert stats.cmh_test([], [], [], [])[:2] == (0.0, 1.0)
    # single-member strata carry no variance
    stat, p, _ = stats.cmh_test(np.array([1]), np.array([0]),
                               np.array([0]), np.array([0]))
    assert stat == 0.0 and p == 1.0


def test_cmh_batched_matches_scalar():
    a = np.array([[8, 1], [8, 81]]); b = np.array([[2, 9], [2, 9]])
    c = np.array([[2, 9], [2, 9]]); d = np.array([[8, 81], [8, 1]])
    stat, p, sign = stats.cmh_test(a, b, c, d)
    for j in range(2):
        s, pp, sg = stats.cmh_test(a[:, j], b[:, j], c[:, j], d[:, j])
        assert np.isclose(stat[j], s) and np.isclose(p[j], pp) and sign[j] == sg


def test_subtype_of_header():
    assert esv.subtype_of("C.IN.0013095_2_11.EF117267") == "C"
    assert esv.subtype_of("01_AE.TH.90.CN0018") == "01_AE"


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
