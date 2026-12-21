"""Fast, network-free unit tests for the research tracks and the entry point.

Run from the project root:  pytest -q
"""
from __future__ import annotations

import itertools
import math

import numpy as np
import pandas as pd
import pytest
from scipy.stats import chi2, fisher_exact, hypergeom

from src import bnab_coverage as bc
from src import env_conservation as ec
from src import env_vulnerability as ev
from src import dms_validation as dv
from src import escape_validation as esv
from src import hiv_fusion_detect as hfd
from src import main as cli
from src import reservoir_model as rm
from src import stratified_model as sm
from src import validate_epitopes as vep
from src import vulnerability_model as vm
from src.lib import align, design, dms, env, io, modeling, stats, structure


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


def test_regression_art_blocks_target_cell_depletion():
    # ART must suppress the infection loss of target cells, not only the
    # infection terms of L and I: 99.5% suppression left dT at its untreated
    # value in the old code. Exact check on the derivative, so it fails on any
    # regression to k*T*V in dT.
    y = [1.0e6, 0.0, 0.0, 1.0e5]
    P = rm.Params()
    untreated = rm.rhs(0.0, y, P)[0]
    treated = rm.rhs(0.0, y, rm.Params(art=rm.ART_BLOCK))[0]
    assert treated > untreated
    assert treated - untreated == pytest.approx(
        rm.ART_BLOCK * P.k * y[0] * y[3])


def test_regression_ati_keeps_base_parameters():
    # The ATI phase used to reset to Params(), silently discarding every
    # perturbed parameter for the whole rebound phase. Compare the latent
    # decay ratio after interruption (not the initial value, which differs
    # already at the end of the cure phase): faster latent death must decay
    # faster. With the old reset both ratios were identical.
    def ratio(r):
        t, Y = r["_phaseD"]
        j = int(np.argmin(np.abs(t - (rm.T_ATI + 30.0))))
        return Y[1, j] / Y[1, 0]

    base = rm.run_scenario(rm.Scenario("base", "", {}))
    fast = rm.run_scenario(rm.Scenario("base", "", {}),
                           base=rm.Params(deltaL=4 * rm.Params().deltaL))
    assert ratio(fast) < ratio(base)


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
    n_params = len(rm.SWEEP_PARAMS) + len(rm.INTERVENTION_PARAMS)
    assert len(rows) == n_params * len(rm.SWEEP_FOLDS) * len(rm.SCENARIOS)
    # the fold-1.0 rows must reproduce the plain run exactly (control on itself)
    for row in (r for r in rows if r["fold"] == 1.0):
        sc = next(s for s in rm.SCENARIOS if s.name == row["scenario"])
        ref = rm.run_scenario(sc)
        assert row["log10_reduction"] == pytest.approx(
            ref["reservoir_log10_reduction_vs_ART"])
        assert row["rebound_day"] == pytest.approx(ref["rebound_day_after_ATI"])


def test_intervention_sweep_scales_the_scenarios_own_knob():
    rows = {(r["parameter"], r["fold"], r["scenario"]): r
            for r in rm.sensitivity_sweep()}
    # 4x excision must reduce the CRISPR reservoir more than the baseline
    base = rm.run_scenario(next(s for s in rm.SCENARIOS if s.name == "CRISPR excision"))
    hi = rows[("edit", 4.0, "CRISPR excision")]
    assert hi["log10_reduction"] >= base["reservoir_log10_reduction_vs_ART"]
    # a knob the scenario does not use changes nothing (ADCC has no lock)
    art = rm.run_scenario(rm.SCENARIOS[0])
    locked = rows[("lock", 4.0, "ART only")]
    assert locked["log10_reduction"] == pytest.approx(
        art["reservoir_log10_reduction_vs_ART"])


def test_extinction_scale_collapses_at_body_size():
    rows = rm.extinction_scale_table(scales=(1.0, 1000.0), n_rep=20, seed=0)
    by = {(r["scenario"], r["scale"]): r["p_extinct"] for r in rows}
    # shock-and-kill cures a few cells with near certainty...
    assert by[("Shock-and-kill", 1.0)] > 0.5
    # ...but not a body-scale reservoir: the number is a scale artifact
    assert by[("Shock-and-kill", 1000.0)] < by[("Shock-and-kill", 1.0)]
    assert by[("Shock-and-kill", 1000.0)] < 0.1


def test_adcc_mechanism_is_conditional_on_art():
    rows = {(r["art_block"], r["scenario"]): r["reservoir_after_cure"]
            for r in rm.adcc_mechanism_check()}
    # with ART off, killing I removes the source of new L
    assert rows[(0.0, "Antibody (ADCC)")] < rows[(0.0, "ART only")]
    # under suppressive ART, L has no infection source: no difference
    assert rows[(rm.ART_BLOCK, "Antibody (ADCC)")] == pytest.approx(
        rows[(rm.ART_BLOCK, "ART only")], rel=1e-3)


def test_rank_stability_baseline_is_identity():
    stability = rm.rank_stability(rm.sensitivity_sweep())
    n_params = len(rm.SWEEP_PARAMS) + len(rm.INTERVENTION_PARAMS)
    assert len(stability) == n_params * len(rm.SWEEP_FOLDS)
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


def test_prior_draws_seeded_reproducible_and_positive():
    a = rm.sample_params(np.random.default_rng(5))
    b = rm.sample_params(np.random.default_rng(5))
    assert a[1] == b[1]
    assert 0.0 < a[1] < 1.0          # ART efficacy is a fraction
    for name in rm.PARAM_PRIORS:
        assert getattr(a[0], name) == getattr(b[0], name)
        assert getattr(a[0], name) > 0.0


def test_prior_medians_are_recovered():
    # control against itself: the lognormal median must come back from 4000 draws
    rng = np.random.default_rng(0)
    vals = {name: [] for name in rm.PARAM_PRIORS}
    for _ in range(4000):
        P, _ = rm.sample_params(rng)
        for name in vals:
            vals[name].append(getattr(P, name))
    for name, prior in rm.PARAM_PRIORS.items():
        assert np.median(vals[name]) == pytest.approx(prior.median, rel=0.1)


def test_ensemble_is_paired_conditioned_and_summarised():
    rows, params = rm.uncertainty_ensemble(n_draws=4, seed=0)
    assert len(params) == 4
    assert len(rows) == 4 * len(rm.SCENARIOS)
    by_draw: dict[int, set] = {}
    for r in rows:
        by_draw.setdefault(r["draw"], set()).add(r["scenario"])
        # only draws that established an untreated set point are kept
        assert r["setpoint_V"] >= rm.MIN_SETPOINT_V
    assert all(s == {sc.name for sc in rm.SCENARIOS}
               for s in by_draw.values())
    summary = rm.ensemble_summary(rows)
    assert {s["scenario"] for s in summary} == {sc.name for sc in rm.SCENARIOS}
    for s in summary:
        assert 0.0 <= s["p_best"] <= 1.0
        assert s["reduction_q05"] <= s["reduction_median"] <= s["reduction_q95"]
    art = next(s for s in summary if s["scenario"] == "ART only")
    assert np.isnan(art["p_above_art"])


def test_wilson_ci_stays_in_range_at_extremes():
    lo, hi = stats.wilson_ci(0, 100)
    assert lo == 0.0 and 0.03 < hi < 0.05      # non-zero width at 0/100
    lo, hi = stats.wilson_ci(100, 100)
    assert hi == pytest.approx(1.0) and 0.95 < lo < 0.97
    assert stats.wilson_ci(50, 100) == pytest.approx((0.404, 0.596), abs=2e-3)
    assert all(np.isnan(stats.wilson_ci(0, 0)))


def test_stochastic_ati_deep_cure_mostly_does_not_rebound():
    rows = {r["scenario"]: r for r in rm.ati_stochastic_table(n_rep=20, seed=0)}
    crispr = rows["CRISPR excision"]
    assert crispr["p_rebound"] == 0.0
    assert crispr["p_extinct"] > 0.8
    # the deterministic ODE rebounds from a fractional cell: the artifact
    assert crispr["deterministic_rebound_day"] > 0
    # challenge: a heavily overdispersed reservoir does not rescue the rebound
    r = rm.run_scenario(next(s for s in rm.SCENARIOS
                             if s.name == "CRISPR excision"))
    wide = rm.stochastic_ati(rm.Params(), r["_y_after_cure"], n_rep=20, seed=0,
                             reservoir_sigma=2.0)
    assert wide["p_rebound"] == 0.0


def test_stochastic_ati_matches_deterministic_for_large_reservoir():
    rows = {r["scenario"]: r for r in rm.ati_stochastic_table(n_rep=20, seed=0)}
    art = rows["ART only"]
    assert art["p_rebound"] == 1.0
    assert art["median_rebound_day"] == pytest.approx(
        art["deterministic_rebound_day"], rel=0.5)


def test_stochastic_ati_split_robust_to_r_and_volume():
    # challenge pass: the split must not hinge on r = 1e-3 or 5000 mL
    rows = rm.ati_stochastic_sensitivity(n_rep=5, seed=0)
    assert len(rows) == 3 * len(rm.ATI_SENS_FOLDS) * len(rm.ATI_SENS_VOLUMES)
    for name in ("CRISPR excision", "Combination"):
        assert max(r["p_rebound"] for r in rows if r["scenario"] == name) <= 0.2
    assert min(r["p_rebound"] for r in rows
               if r["scenario"] == "Shock-and-kill") >= 0.6


def test_stochastic_ati_seeded_reproducible():
    P = rm.Params()
    y0 = (1e6, 10.0, 0.0, 0.5)
    a = rm.stochastic_ati(P, y0, n_rep=10, seed=3)
    b = rm.stochastic_ati(P, y0, n_rep=10, seed=3)
    assert a == b


def test_ati_comparison_matches_thresholds():
    rows, _ = rm.uncertainty_ensemble(n_draws=3, seed=0)
    studies = rm.load_ati_studies()
    assert studies
    out = rm.ati_comparison(rows)
    assert out
    for r in out:
        assert r["threshold_copies"] in rm.REBOUND_THRESHOLDS
        frac = r["model_frac_not_rebounded"]
        # nan when the study reports no time point to compare against
        assert np.isnan(frac) or 0.0 <= frac <= 1.0
    # a study with an endpoint the model does not report is skipped, not faked
    fake = [{"study": "x", "n": "1", "threshold_copies": "123",
             "timepoint_days": "10", "median_days": "5",
             "frac_not_rebounded": "0.5", "comparable": "yes", "source": "x"}]
    assert rm.ati_comparison(rows, studies=fake) == []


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
    for k in ("p_extinct", "ci_lo", "ci_hi", "mean_latent_end",
              "median_extinction_day"):
        assert same(a[k], b[k])
    assert a["method"] == b["method"]
    # different seed -> different stream
    assert a["mean_latent_end"] != c["mean_latent_end"]


def test_extinction_mean_matches_full_ode():
    # control against itself: the SSA mean follows the full 4-compartment ODE
    # (explicit virions, deterministic T), not a reduced quasi-steady-state one
    P = rm.Params(art=rm.ART_BLOCK)
    y0 = np.array([1e6, 30.0, 1.0, 20.0])
    out = rm.stochastic_extinction(P, y0, days=100, n_rep=400, seed=3)
    _, Y = rm.integrate(y0, P, 0, 100, n=100)
    assert np.isclose(out["mean_latent_end"], Y[1, -1], rtol=0.25)


def test_extinction_requires_sterile_virions():
    # L = I = 0 but virions remain: not extinct while V > 0. With infection
    # blocked (art=1) they clear and extinction follows; with k live they can
    # re-seed infection, so the empty cell compartment is not a cure.
    y0 = (1e6, 0.0, 0.0, 1000.0)
    blocked = rm.stochastic_extinction(rm.Params(art=1.0), y0, days=10, n_rep=10,
                                       seed=0)
    assert blocked["p_extinct"] == 1.0
    live = rm.stochastic_extinction(rm.Params(art=0.0), y0, days=10, n_rep=10,
                                    seed=0)
    assert live["p_extinct"] < 1.0


def test_extinction_bound_skips_only_negligible_runs():
    # A huge reservoir cannot be skipped when editing can still clear it...
    P = rm.Params(art=rm.ART_BLOCK, edit=0.5)
    out = rm.stochastic_extinction(P, (1e6, 500.0, 0.0), days=100, n_rep=5,
                                   seed=0, bound_skip=1e-3)
    assert out["method"] == "ssa"
    # ...but an unkillable one is reported as a bound, not as a measured zero.
    out = rm.stochastic_extinction(rm.Params(art=rm.ART_BLOCK), (1e6, 1e4, 0.0),
                                   days=100, n_rep=5, seed=0, bound_skip=1e-3)
    assert out["method"] == "bound"
    assert out["p_extinct"] == 0.0
    assert 0.0 <= out["p_upper"] < 1e-3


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


def test_regression_missing_ic50_is_not_resistance(tmp_path):
    # Unmeasured cells must stay missing: filling them with a big IC50 would
    # read as resistance and shrink coverage.
    path = tmp_path / "matrix.csv"
    path.write_text("bnab,class,s0,s1\n"
                    "A1,X,0.1,NA\n"
                    "A2,X,,50\n")
    panel = bc.load_matrix(str(path))
    assert panel.ic50[0, 0] == pytest.approx(0.1)
    assert np.isnan(panel.ic50[0, 1])
    assert np.isnan(panel.ic50[1, 0])
    out = bc.evaluate_combo(panel, (0, 1))
    assert out["covered"] == 1              # s0 via A1, s1 not held by A2
    assert out["missing_measurements"] == 2
    # a missing cell alone can never become a neutralisation
    assert bc.evaluate_combo(panel, (1,))["covered"] == 0


def test_save_load_roundtrip_keeps_missing(tmp_path):
    ic50 = np.array([[0.1, np.nan], [np.nan, 50.0]])
    panel = bc.Panel(["A1", "A2"], ["X", "Y"], ["s0", "s1"], ic50,
                     np.zeros((2, len(bc.CLASSES)), bool))
    path = tmp_path / "m.csv"
    bc.save_matrix(panel, str(path))
    back = bc.load_matrix(str(path))
    assert back.strains == panel.strains
    assert np.allclose(back.ic50, ic50, equal_nan=True)


def test_load_matrix_rejects_ragged_rows(tmp_path):
    path = tmp_path / "bad.csv"
    path.write_text("bnab,class,s0,s1\nA1,X,0.1\n")
    with pytest.raises(ValueError):
        bc.load_matrix(str(path))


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


def test_group_stretches_merges_within_gap():
    # consecutive candidates merge when the gap is <= 3; the boundary 3 merges
    assert ev.group_stretches([1, 2, 5, 10, 11, 15]) == [[1, 2, 5], [10, 11], [15]]


def test_group_stretches_edge_cases():
    assert ev.group_stretches([]) == []
    assert ev.group_stretches([7]) == [[7]]
    assert ev.group_stretches([1, 4]) == [[1, 4]]    # gap exactly STRETCH_GAP
    assert ev.group_stretches([1, 5]) == [[1], [5]]  # gap > STRETCH_GAP


def test_dedup_by_identity_collapses_near_duplicates():
    rng = np.random.default_rng(0)
    ref = "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), 300))
    s1 = ref
    # one point mutation: same individual/cluster, must collapse
    s2 = ref[:100] + ("A" if ref[100] != "A" else "C") + ref[101:]
    # a completely different sequence stays
    s3 = "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), 300))
    kept = env.dedup_by_identity(ref, [s1, s2, s3])
    assert kept == [s1, s3]
    # adversarial: empty input and a single sequence
    assert env.dedup_by_identity(ref, []) == []
    assert env.dedup_by_identity(ref, [s3]) == [s3]


# ---------------------------------------------------------------- Track 1c
def test_is_contact_shifts_from_zero_based():
    # a contact at 0-based index 3 is HxB2 position 4, never position 3
    assert vep.is_contact(4, {3}) == 1
    assert vep.is_contact(3, {3}) == 0
    assert vep.is_contact(1, {0}) == 1
    assert vep.is_contact(1, set()) == 0


def test_fair_universe_excludes_missing_values(tmp_path, monkeypatch):
    import pandas as pd
    rng = np.random.default_rng(31)
    monkeypatch.setattr(env.paths, "OUT", str(tmp_path))
    for _ in range(50):
        n = int(rng.integers(1, 16))
        df = pd.DataFrame({
            "hxb2_pos": list(range(1, n + 1)),
            "rel_sasa": [rng.choice([float("nan"), rng.random()]) for _ in range(n)],
            "cluster_robustness": [rng.choice([float("nan"), rng.random()]) for _ in range(n)],
        })
        df.to_csv(tmp_path / "env_vulnerability.csv", index=False)
        got = set(env.load_fair_universe()["hxb2_pos"])
        want = {int(p) for p, s, r in zip(df["hxb2_pos"], df["rel_sasa"],
                                         df["cluster_robustness"])
                if not (np.isnan(s) or np.isnan(r))}
        assert got == want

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


def test_chain_molecules_parses_wrapped_compnd(tmp_path):
    # COMPND is wrapped over lines and split by MOL_ID; chains are comma lists
    p = tmp_path / "x.pdb"
    p.write_text(
        "HEADER    VIRAL PROTEIN\n"
        "COMPND    MOL_ID: 1;\n"
        "COMPND   2 MOLECULE: ENVELOPE GLYCOPROTEIN GP160;\n"
        "COMPND   3 CHAIN: G, A;\n"
        "COMPND   6 MOL_ID: 2;\n"
        "COMPND   7 MOLECULE: ANTIGEN BINDING FRAGMENT OF HEAVY CHAIN: ANTIBODY VRC01;\n"
        "COMPND   8 CHAIN: H, B;\n"
        "COMPND  13 MOL_ID: 3;\n"
        "COMPND  14 MOLECULE: CD4 RECEPTOR;\n"
        "COMPND  15 CHAIN: R;\n"
        "ATOM      1  CA  ALA A   1\n")
    names = structure.chain_molecules(str(p))
    assert names["A"] == "ENVELOPE GLYCOPROTEIN GP160"
    assert names["B"].startswith("ANTIGEN BINDING FRAGMENT")
    assert names["R"] == "CD4 RECEPTOR"
    assert structure.is_antibody_chain(names["B"])
    assert not structure.is_antibody_chain(names["A"])
    assert not structure.is_antibody_chain(names["R"])


def test_antibody_partners_excludes_receptor_and_short_chains():
    chains = {"A": ("E" * 100, []), "H": ("Q" * 80, []),
              "R": ("W" * 90, []), "P": ("S" * 5, [])}
    env_chains = {"A": {0: 0}}
    molecules = {"A": "ENVELOPE GP160", "H": "FAB HEAVY CHAIN",
                 "R": "CD4 RECEPTOR", "P": "PEPTIDE"}
    # H is the only antibody; R is a receptor, P is too short, A is Env
    assert structure.antibody_partners(chains, env_chains, molecules) == ["H"]


def test_antibody_partners_falls_back_without_compnd():
    chains = {"A": ("E" * 100, []), "H": ("Q" * 80, []), "P": ("S" * 5, [])}
    # no annotations: every long non-Env chain, as before (documented fallback)
    assert structure.antibody_partners(chains, {"A": {0: 0}}, {}) == ["H"]


def test_env_chains_vetoes_annotated_antibody():
    ref = "MKTAYIAKQRQISFVKSHFSRQDILDLWIYHTQGYFPQ" * 5  # 200 aa
    # an antibody chain aligns to the reference just like Env would...
    chains = {"A": (ref, []), "H": (ref, [])}
    molecules = {"A": "ENVELOPE GP160", "H": "FAB HEAVY CHAIN"}
    out = structure.env_chains(chains, ref, molecules)
    # ...but the COMPND annotation vetoes it
    assert set(out) == {"A"}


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


def test_resistant_mask_pins_label_encoding():
    # bNAb-ReP IC50_50 labels: 1 = neutralized (sensitive), 0 = resistant.
    # Cross-checked against CATNAP VRC01 IC50s: 589/591 strains agree when 1
    # is read as sensitive at the 50 ug/ml threshold.
    assert list(esv.resistant_mask(np.array([1, 0, 1, 0]))) == [False, True, False, True]


def test_regression_escape_direction():
    # bNAb-ReP label 1 = neutralization sensitive, so escape variants must be
    # enriched in resistant strains; the opposite direction is not escape.
    resistant = np.array([True] * 10 + [False] * 10)
    codes = np.zeros(20, dtype=int)
    col = np.array(["A"] * 10 + ["B"] * 10)  # A only in resistant, B only in sensitive
    out = esv.variant_tests(col, resistant, codes, groups=1)
    by_rd = {round(rd, 6): sign for _, _, rd, sign in out}
    assert by_rd[1.0] == 1     # A marks resistance -> escape direction
    assert by_rd[-1.0] == -1   # B marks sensitivity -> never called escape
    # adversarial: one label everywhere means no contrast, no tests
    assert esv.variant_tests(col, np.ones(20, bool), codes, groups=1) == []
    assert esv.variant_tests(col, np.zeros(20, bool), codes, groups=1) == []


def test_matched_hits_counts_every_draw():
    # two positives whose only control is the same contact position must count
    # two hits per replicate; a set of control positions would count one.
    cand = {10: np.array([99]), 11: np.array([99])}
    hits = esv.matched_hits(cand, {99}, n_perm=50, rng=np.random.default_rng(0))
    assert hits.shape == (50,)
    assert np.all(hits == 2)


# ---------------------------------------------------------------- Track 1e
def test_quartile_labels_keep_missing_values_nan():
    """Regression: missing values were labelled 0 and entered the AUC as negatives."""
    import pandas as pd
    s = pd.Series([1.0, float("nan"), 3.0, 4.0])
    high = dv.labels_quartile(s, high=True)
    assert high.isna().tolist() == [False, True, False, False]
    assert high.dropna().tolist() == [0.0, 0.0, 1.0]  # q75 = 3.5


def test_quartile_labels_threshold_is_inclusive():
    import pandas as pd
    s = pd.Series([1.0, 2.0, 3.0, 4.0])
    # q75 = 3.25 -> only 4; q25 = 1.75 -> only 1
    assert dv.labels_quartile(s, high=True).tolist() == [0.0, 0.0, 0.0, 1.0]
    assert dv.labels_quartile(s, high=False).tolist() == [1.0, 0.0, 0.0, 0.0]
    # ties at the threshold all count (inclusive >=)
    t = pd.Series([1.0, 2.0, 2.0, 2.0])
    assert dv.labels_quartile(t, high=True).sum() == 3  # q75 = 2.0


def test_quartile_labels_constant_empty_and_all_nan():
    import pandas as pd
    c = pd.Series([5.0, 5.0, 5.0])
    assert dv.labels_quartile(c, high=True).tolist() == [1.0, 1.0, 1.0]
    assert dv.labels_quartile(c, high=False).tolist() == [1.0, 1.0, 1.0]
    assert dv.labels_quartile(pd.Series([], dtype=float), high=True).empty
    assert dv.labels_quartile(
        pd.Series([float("nan")] * 2), high=True).isna().all()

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


def test_stratified_rank_matches_spec_transcription():
    # clean case: distinct exposure 0..n-1, n divisible by n_strata, so the
    # qcut bins are the contiguous equal blocks and the spec transcription
    # ((rank - 1/2) / size per stratum) is exact
    n, k = 20, 4
    rng = np.random.default_rng(5)
    exposure = np.arange(n, dtype=float)
    robust = rng.permutation(n).astype(float)
    out = sm.stratified_rank(robust, exposure, n_strata=k)
    size = n // k
    for b in range(k):
        idx = np.arange(b * size, (b + 1) * size)
        ranks = np.argsort(np.argsort(robust[idx])) + 1
        assert np.allclose(out[idx], (ranks - 0.5) / size)


def test_stratified_rank_properties():
    # proper percentiles, and equal-exposure positions (same qcut stratum)
    # are ranked against each other only
    rng = np.random.default_rng(6)
    n = 40
    exposure = rng.integers(0, 6, n).astype(float)  # ties
    robust = rng.uniform(0, 1, n)
    out = sm.stratified_rank(robust, exposure, n_strata=4)
    assert np.all((out > 0) & (out <= 1))
    for i in range(n):
        for j in range(n):
            if exposure[i] == exposure[j] and robust[i] < robust[j]:
                assert out[i] < out[j]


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


def test_nested_loo_held_out_labels_do_not_change_its_l2():
    # nested CV selects L2 for an antibody from the OTHER antibodies only, so
    # rewriting the held-out antibody's own labels must not change its choice
    import pandas as pd
    rng = np.random.default_rng(0)
    n = 12
    U = pd.DataFrame({"rel_sasa": rng.uniform(0, 1, n),
                      "median_effect": rng.uniform(-2, 1, n)},
                     index=np.arange(100, 100 + n))
    esc = pd.DataFrame({ab: rng.uniform(0, 1, n) for ab in ("ab1", "ab2", "ab3")},
                       index=U.index)
    X = vm.feature_matrix(U)
    _, chosen = vm.nested_loo(X, esc, U, l2_grid=(0.1, 1.0))
    flipped = esc.copy()
    flipped["ab1"] = flipped["ab1"].to_numpy()[::-1]
    _, chosen2 = vm.nested_loo(X, flipped, U, l2_grid=(0.1, 1.0))
    assert chosen2["ab1"] == chosen["ab1"]
    # the labels really changed, so the invariance above is not vacuous
    y1 = modeling.antibody_labels(esc["ab1"])[1]
    y2 = modeling.antibody_labels(flipped["ab1"])[1]
    assert not np.array_equal(y1, y2)


def _toy_dms(n=120, n_ab=5, seed=0):
    import pandas as pd
    rng = np.random.default_rng(seed)
    positions = np.arange(1, n + 1)
    U = pd.DataFrame({"rel_sasa": rng.uniform(size=n),
                      "median_effect": rng.normal(size=n)}, index=positions)
    esc = pd.DataFrame({f"ab{i}": rng.normal(size=n) for i in range(n_ab)},
                       index=positions)
    return U, esc


def test_frozen_model_ignores_test_labels():
    import pandas as pd
    U, esc = _toy_dms()
    model = vm.fit_frozen(U, esc)
    before = {k: np.copy(v) for k, v in model.items()}
    a = vm.score_frozen(model, U, esc)
    rng = np.random.default_rng(1)
    shuffled = pd.DataFrame(
        {c: rng.permutation(esc[c].to_numpy()) for c in esc.columns},
        index=esc.index)
    b = vm.score_frozen(model, U, shuffled)
    # the frozen weights are untouched by the test data
    assert all(np.array_equal(before[k], model[k]) for k in before)
    # and shuffled test labels score at chance
    assert abs(b["mean_auc"] - 0.5) < 0.2
    assert a["mean_auc"] != b["mean_auc"]


def test_frozen_scoring_is_per_antibody():
    U, esc = _toy_dms()
    model = vm.fit_frozen(U, esc)
    full = vm.score_frozen(model, U, esc)
    single = vm.score_frozen(model, U, esc[["ab0"]])
    # one antibody's AUC cannot depend on which other antibodies are scored
    assert full["per_antibody"]["ab0"] == pytest.approx(single["per_antibody"]["ab0"])


def test_frozen_transfer_follows_a_shared_rule():
    import pandas as pd
    rng = np.random.default_rng(2)
    n = 200
    pos = np.arange(1, n + 1)
    U = pd.DataFrame({"rel_sasa": rng.uniform(size=n),
                      "median_effect": rng.normal(size=n)}, index=pos)
    # escape is driven by exposure in both strains: transfer must beat chance
    esc_train = pd.DataFrame({f"ab{i}": U["rel_sasa"] + rng.normal(0, 0.5, n)
                              for i in range(5)}, index=pos)
    esc_test = pd.DataFrame({f"tb{i}": U["rel_sasa"] + rng.normal(0, 0.5, n)
                             for i in range(4)}, index=pos)
    model = vm.fit_frozen(U, esc_train)
    out = vm.score_frozen(model, U, esc_test)
    assert out["mean_auc"] > 0.6
    assert out["n_above_chance"] == len(out["per_antibody"])
    # falsification: a test strain with the opposite rule must score below chance
    esc_flip = pd.DataFrame({f"tb{i}": -U["rel_sasa"] + rng.normal(0, 0.5, n)
                             for i in range(4)}, index=pos)
    flipped = vm.score_frozen(model, U, esc_flip)
    assert flipped["mean_auc"] < 0.4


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


def test_regression_contact_positions_are_zero_based():
    # structure contacts are 0-based HxB2 indices while hxb2_pos is 1-based:
    # a contact at index 5 is HxB2 position 6 and must not match position 5.
    import pandas as pd
    uni = pd.DataFrame({"hxb2_pos": [5, 6, 100, 101],
                        "rel_sasa": [0.1, 0.2, 0.3, 0.4]})
    on = esv.contact_enrichment(uni, {6}, {5}, n_perm=100, seed=0)
    off = esv.contact_enrichment(uni, {5}, {5}, n_perm=100, seed=0)
    assert on["hits"] == 1
    assert off["hits"] == 0


def test_contact_enrichment_shift_equivariant():
    # shifting the universe, the positive set and the contacts by the same
    # offset must not change the overlap: no absolute numbering is assumed.
    import pandas as pd
    uni = pd.DataFrame({"hxb2_pos": [10, 11, 50, 51, 52],
                        "rel_sasa": [0.1, 0.2, 0.3, 0.4, 0.5]})
    a = esv.contact_enrichment(uni, {11, 51}, {10}, n_perm=50, seed=0)
    shifted = uni.assign(hxb2_pos=uni["hxb2_pos"] + 7)
    b = esv.contact_enrichment(shifted, {18, 58}, {17}, n_perm=50, seed=0)
    assert a["hits"] == b["hits"] == 1


# ---------------------------------------------------------------- Track 1d permutations
def test_regression_protective_variant_not_called_escape():
    # C marks only SENSITIVE strains (label 1): a protection signal, not escape.
    # A and B are balanced. No method may call this column; without the
    # direction filter the C variant would be significant.
    col = np.array(list("C" * 8 + "A" * 8 + "B" * 8))
    sensitive = np.array([True] * 8 + [True] * 4 + [False] * 4 + [True] * 4 + [False] * 4)
    labels = np.where(sensitive, 1, 0)  # bNAb-ReP: 1 = sensitive, 0 = resistant
    A = col.reshape(-1, 1)
    subtypes = np.array(["X"] * 12 + ["Y"] * 12)
    sig = esv.significant_columns(A, esv.resistant_mask(labels), subtypes)
    assert not any(mask.any() for mask in sig.values())


def test_permute_within_preserves_group_counts():
    labels = np.array([0, 1, 1, 0, 0, 1, 0, 1])
    groups = np.array(["A", "A", "A", "B", "B", "B", "C", "C"])
    out = esv.permute_within(labels, groups, np.random.default_rng(0))
    for g in np.unique(groups):
        assert sorted(out[groups == g]) == sorted(labels[groups == g])
    assert not np.array_equal(out, labels)  # this seed does not return identity


def test_permutation_control_schema(monkeypatch):
    # synthetic panel: 2 subtypes x 10 strains, one column, half resistant
    A = np.array(list("A" * 10 + "B" * 10)).reshape(-1, 1)
    subtypes = np.array(["X"] * 10 + ["Y"] * 10)
    labels = np.array([0] * 5 + [1] * 5 + [0] * 5 + [1] * 5)  # 0 = resistant
    monkeypatch.setattr(esv, "load_labelled", lambda bnab: (A, subtypes, labels))
    rows = esv.permutation_control("fake", n_perm=5, seed=0)
    assert {r["method"] for r in rows} == {"pooled_fisher", "pooled_fisher_global",
                                          "cmh_subtype", "cmh_subtype_global"}
    for r in rows:
        assert 0 < r["p_perm"] <= 1
        assert r["null_max"] >= r["null_mean"] >= 0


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


# ---------------------------------------------------------------- Track 5
def test_parse_summary_skips_malformed_rows(tmp_path):
    path = tmp_path / "sample.summary"
    path.write_text("transcript\tfusion_genes\tclassification\n"
                    "t1\tCCR5::HIV1\tLowConfidence\n"
                    "truncated\trow\n")
    assert hfd.parse_summary(str(path)) == [
        {"transcript": "t1", "fusion_genes": "CCR5::HIV1",
         "classification": "LowConfidence"}]


def test_normalize_pair_is_order_independent():
    assert hfd.normalize_pair("CCR5", "HIV1") == hfd.normalize_pair("HIV1", "CCR5")


def test_called_pairs_dedupes_and_skips_nonfusions():
    rows = [{"fusion_genes": "CCR5::HIV1"}, {"fusion_genes": "HIV1::CCR5"},
            {"fusion_genes": "single-gene"}]
    assert hfd.called_pairs(rows) == {("CCR5", "HIV1")}


def test_validate_counts_tp_fp_fn():
    called = {("CCR5", "HIV1"), ("TPMT", "HIV1")}
    expected = {("CCR5", "HIV1"), ("CD4", "HIV1")}
    stats = hfd.validate(called, expected)
    assert (stats["true_positives"], stats["false_positives"],
            stats["false_negatives"]) == (1, 1, 1)
    assert stats["sensitivity"] == pytest.approx(0.5)
    assert stats["precision"] == pytest.approx(0.5)


def test_validate_empty_control_has_no_sensitivity():
    # falsification: an empty control run must not report 100% sensitivity
    stats = hfd.validate(set(), set())
    assert stats["sensitivity"] is None and stats["precision"] is None


def test_truth_pairs_uses_transcript_to_gene_map():
    truth = [{"host_transcript": "ENST1", "hiv_transcript": "HIV1_gag",
              "fragments": "3"}]
    assert hfd.truth_pairs(truth, {"ENST1": "CCR5"}) == {("CCR5", "HIV1")}


def test_truth_pairs_rejects_unmapped_transcript():
    # An annotation miss must fail loudly: silently dropping the row shrinks
    # the truth set and inflates sensitivity.
    truth = [{"host_transcript": "ENST1", "hiv_transcript": "HIV1_gag",
              "fragments": "3"},
             {"host_transcript": "ENST_UNKNOWN", "hiv_transcript": "HIV1_env",
              "fragments": "1"}]
    with pytest.raises(ValueError, match="ENST_UNKNOWN"):
        hfd.truth_pairs(truth, {"ENST1": "CCR5"})


def test_transcript_genes_reads_tab(tmp_path):
    path = tmp_path / "anno.tab"
    path.write_text("name\tname2\tchrom\nENST1\tCCR5\tchr3\nshort\n")
    assert hfd.transcript_genes(str(path)) == {"ENST1": "CCR5"}


def test_same_locus_matches_overlapping_genes():
    loci = {"CCR5": ("chr3", 100, 200), "CCR5AS": ("chr3", 150, 250),
            "TPMT": ("chr6", 10, 20)}
    assert hfd.same_locus("CCR5", "CCR5AS", loci)
    assert hfd.same_locus("CCR5", "CCR5", loci)
    assert not hfd.same_locus("CCR5", "TPMT", loci)


def test_same_locus_unknown_gene_only_matches_itself():
    assert not hfd.same_locus("UNKNOWN", "CCR5", {"CCR5": ("chr3", 100, 200)})
    assert hfd.same_locus("HIV1", "HIV1", {})


def test_match_pairs_locus_level_counts_antisense_as_tp():
    loci = {"CCR5": ("chr3", 100, 200), "CCR5AS": ("chr3", 150, 250),
            "HIV1": ("chrHIV", 0, 9000)}
    assert hfd.match_pairs({("CCR5AS", "HIV1")}, {("CCR5", "HIV1")}, loci) == (1, 0, 0)


def test_regression_match_pairs_is_maximum_not_greedy():
    # (A,Y) matches both calls, (X,B1) only the first. Greedy spends the
    # first call on (A,Y) and strands (X,B1) -> tp 1; the maximum is 2.
    loci = {"A": ("chr1", 5, 15), "X": ("chr1", 0, 10), "Z": ("chr1", 12, 22),
            "Y": ("chr2", 5, 15), "B1": ("chr2", 0, 10), "B2": ("chr2", 12, 22)}
    expected = {("A", "Y"), ("X", "B1")}
    called = {("X", "B1"), ("Z", "B2")}
    assert hfd.match_pairs(called, expected, loci) == (2, 0, 0)


def test_match_pairs_is_maximum_matching_against_scipy():
    # independent oracle: Hopcroft-Karp (scipy) on random compatibility graphs
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_bipartite_matching
    rng = np.random.default_rng(0)
    genes = ["g1", "g2", "g3", "g4", "g5"]
    # disjoint loci, so a pair matches iff both symbols agree
    loci = {g: ("chr1", i * 100, i * 100 + 50) for i, g in enumerate(genes)}
    for _ in range(80):
        exp = {tuple(sorted(str(x) for x in rng.choice(genes, 2, replace=False)))
               for _ in range(rng.integers(1, 5))}
        calls = {tuple(sorted(str(x) for x in rng.choice(genes, 2, replace=False)))
                 for _ in range(rng.integers(1, 5))}
        tp, fp, fn = hfd.match_pairs(calls, exp, loci)
        E, C = sorted(exp), sorted(calls)
        adj = np.array([[hfd._pair_matches(e, c, loci) for c in C] for e in E])
        ref = (int((maximum_bipartite_matching(csr_matrix(adj)) != -1).sum())
               if adj.any() else 0)
        assert tp == ref
        assert (fp, fn) == (len(calls) - tp, len(exp) - tp)


def test_gene_loci_merges_transcripts(tmp_path):
    path = tmp_path / "anno.tab"
    path.write_text("name\tname2\tchrom\ttxStart\ttxEnd\n"
                    "T1\tCCR5\tchr3\t100\t200\nT2\tCCR5\tchr3\t150\t300\n"
                    "T3\tTPMT\tchr6\t5\t9\n")
    assert hfd.gene_loci(str(path)) == {"CCR5": ("chr3", 100, 300),
                                       "TPMT": ("chr6", 5, 9)}


def test_run_writes_to_requested_path(tmp_path):
    tab = tmp_path / "a.tab"
    tab.write_text("name\tname2\tchrom\ttxStart\ttxEnd\nENST1\tCCR5\tchr3\t100\t200\n")
    summ = tmp_path / "s.summary"
    summ.write_text("transcript\tfusion_genes\nx\tCCR5::HIV1\n")
    truth = tmp_path / "t.csv"
    truth.write_text("host_transcript,hiv_transcript,fragments\nENST1,HIV1_gag,3\n")
    out = tmp_path / "o.csv"
    hfd.run(summary=str(summ), truth=str(truth), tab=str(tab), out=str(out))
    assert out.exists()


def test_parse_sam_segments_collects_primary_and_sa(tmp_path):
    sam = tmp_path / "a.sam"
    sam.write_text("@HD\tVN:1.0\n"
                   "r1\t0\tENST1|g1|\t1\t60\t50M\t*\t0\t0\tACGT\tIIII"
                   "\tSA:Z:ENST2|g2|,100,+,50M,60,0;\n"
                   "r2\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n")
    assert hfd.parse_sam_segments(str(sam)) == {
        "r1": {"ENST1|g1|", "ENST2|g2|"}}


def test_aligned_query_length_ignores_clips_and_deletions():
    assert hfd.aligned_query_length("8S27M16S") == 27
    assert hfd.aligned_query_length("10M5D10M") == 20


def test_parse_sam_segments_quality_filters(tmp_path):
    sam = tmp_path / "a.sam"
    sam.write_text("@HD\tVN:1.0\n"
                   "r1\t0\tENST1|g1|\t1\t60\t50M\t*\t0\t0\tACGT\tIIII"
                   "\tSA:Z:ENST2|g2|,100,+,50M,60,0;\n"
                   "r2\t0\tENST3|g3|\t1\t0\t27M\t*\t0\t0\tACGT\tIIII"
                   "\tSA:Z:ENST4|g4|,100,+,27M,0,0;\n")
    assert hfd.parse_sam_segments(str(sam)) == {
        "r1": {"ENST1|g1|", "ENST2|g2|"},
        "r2": {"ENST3|g3|", "ENST4|g4|"}}
    # strict: r2's 27bp MAPQ-0 segments are dropped entirely
    assert hfd.parse_sam_segments(str(sam), min_seg_len=40, min_mapq=20) == {
        "r1": {"ENST1|g1|", "ENST2|g2|"}}


def test_reference_genes_maps_hiv_and_host_names():
    genes = hfd.reference_genes({"HIV1_gag|HIV1|", "ENST1|x|"}, {"ENST1": "CCR5"})
    assert genes == {"HIV1", "CCR5"}


def test_upper_bound_zero_events():
    # for large n the bound approaches 3/n (the rule of three)
    assert abs(hfd.upper_bound_zero_events(1_000_000) * 1_000_000 - 2.996) < 0.01
    assert hfd.upper_bound_zero_events(1000) > hfd.upper_bound_zero_events(1_000_000)
    assert hfd.upper_bound_zero_events(100, confidence=0.99) > hfd.upper_bound_zero_events(100)
    try:
        hfd.upper_bound_zero_events(0)
        assert False
    except ValueError:
        pass


def test_load_pair_counts_reads_csv(tmp_path):
    p = tmp_path / "pairs.csv"
    p.write_text("gene1,gene2,reads\nHIV1,KLF15,7\nCCR5,HIV1,2\n")
    assert hfd.load_pair_counts(str(p)) == {("HIV1", "KLF15"): 7, ("CCR5", "HIV1"): 2}


def test_recurrent_pairs_requires_multiple_runs():
    runs = [{("CCR5", "HIV1"): 3, ("KLF15", "HIV1"): 9},
            {("CCR5", "HIV1"): 1, ("TNFRSF25", "HIV1"): 4}]
    assert hfd.recurrent_pairs(runs) == {("CCR5", "HIV1"): [3, 1]}


def test_chimera_gene_pair_counts_only_multi_gene_reads():
    segments = {"r1": {"ENST1|x|", "HIV1_gag|HIV1|"},
                "r2": {"ENST1|x|", "HIV1_tat|HIV1|"},
                "r3": {"ENST1|x|"}}
    counts = hfd.chimera_gene_pair_counts(segments, {"ENST1": "CCR5"})
    assert counts == {("CCR5", "HIV1"): 2}


# ------------------------------------------------ covering arrays and Halton
def test_covering_array_covers_every_pair():
    levels = [3, 3, 3, 3, 2]
    arr = design.covering_array(levels, strength=2)
    assert arr.shape[1] == len(levels)
    for c1, c2 in itertools.combinations(range(len(levels)), 2):
        seen = {tuple(row) for row in arr[:, [c1, c2]].tolist()}
        assert seen == set(itertools.product(range(levels[c1]), range(levels[c2])))
    # far fewer runs than the full grid
    assert len(arr) < int(np.prod(levels))


def test_covering_array_strength_k_is_full_factorial():
    # every 3-tuple is exactly one row when strength == number of columns
    arr = design.covering_array([2, 2, 2], strength=3)
    assert len(arr) == 2 ** 3
    assert {tuple(row) for row in arr.tolist()} == set(itertools.product(range(2), repeat=3))


def test_covering_array_strength_one_uses_widest_column():
    arr = design.covering_array([2, 3, 1], strength=1)
    assert len(arr) == 3
    for c, m in enumerate([2, 3, 1]):
        assert set(arr[:, c].tolist()) == set(range(m))


def test_covering_array_deterministic_and_validates():
    assert np.array_equal(design.covering_array([2, 2, 2], 2),
                          design.covering_array([2, 2, 2], 2))
    with pytest.raises(ValueError):
        design.covering_array([2, 2], strength=3)
    with pytest.raises(ValueError):
        design.covering_array([2, 0], strength=1)
    with pytest.raises(ValueError):
        design.covering_array([], strength=1)


def test_radical_inverse_exact_values():
    assert design.radical_inverse(1, 2) == 0.5
    assert design.radical_inverse(2, 2) == 0.25
    assert design.radical_inverse(3, 2) == 0.75
    assert design.radical_inverse(1, 3) == pytest.approx(1 / 3)
    assert design.radical_inverse(3, 3) == pytest.approx(1 / 9)
    with pytest.raises(ValueError):
        design.radical_inverse(-1, 2)
    with pytest.raises(ValueError):
        design.radical_inverse(1, 1)


def test_halton_shape_bases_and_integration():
    pts = design.halton(256, 2)
    assert pts.shape == (256, 2)
    assert ((pts >= 0) & (pts < 1)).all()
    # dimension 0 is van der Corput base 2, dimension 1 base 3
    assert pts[0, 0] == 0.5 and pts[1, 0] == 0.25 and pts[2, 0] == 0.75
    assert pts[0, 1] == pytest.approx(1 / 3)
    # deterministic QMC estimate of int x^2 y^2 over [0,1)^2 = 1/9
    est = float(np.mean((pts ** 2).prod(axis=1)))
    assert abs(est - 1 / 9) < 5e-3
    assert np.array_equal(pts, design.halton(256, 2))
    with pytest.raises(ValueError):
        design.halton(0, 2)
    with pytest.raises(ValueError):
        design.halton(4, 2, bases=[2])


# ------------------------------------------------- exact hypergeometric tests
def test_hypergeom_sf_exact_and_matches_scipy():
    cases = [(3, 10, 5, 20), (1, 5, 2, 5), (5, 5, 5, 5), (7, 30, 15, 60)]
    for k, n, K, N in cases:
        expected = float(hypergeom.sf(k - 1, N, K, n)) if k > 0 else 1.0
        assert stats.hypergeom_sf(k, n, K, N) == pytest.approx(expected, rel=1e-12)
    # the tail is 1 at k=0 and 0 beyond the support
    assert stats.hypergeom_sf(0, 10, 5, 20) == 1.0
    assert stats.hypergeom_sf(6, 10, 5, 20) == 0.0
    # telescoping the tail gives a total mass of 1
    total = sum(stats.hypergeom_sf(i, 10, 5, 20) - stats.hypergeom_sf(i + 1, 10, 5, 20)
                for i in range(6))
    assert total == pytest.approx(1.0)
    with pytest.raises(ValueError):
        stats.hypergeom_sf(1, 21, 5, 20)


def test_fisher_exact_matches_scipy_and_extremes():
    for table in ([[1, 9], [11, 3]], [[8, 2], [1, 5]], [[3, 0], [0, 3]],
                  [[5, 0], [0, 7]]):
        (a, b), (c, d) = table
        assert stats.fisher_exact_2x2(a, b, c, d) == pytest.approx(
            fisher_exact(table)[1], rel=1e-10, abs=1e-15)
    # fully discordant 2x2: both extreme tables are equally likely
    assert stats.fisher_exact_2x2(0, 5, 5, 0) == pytest.approx(2 / 252)
    # degenerate margins carry no information
    assert stats.fisher_exact_2x2(0, 0, 0, 0) == 1.0
    assert stats.fisher_exact_2x2(3, 0, 3, 0) == 1.0
    with pytest.raises(ValueError):
        stats.fisher_exact_2x2(-1, 2, 3, 4)


# ---------------------------------------------------------- stable hashing
def test_stable_hash_is_polynomial_hash():
    base, mod = io.HASH_BASE, io.HASH_MOD
    assert io.stable_hash(b"") == 0
    # independently derived: Horner over b"abc"
    assert io.stable_hash(b"abc") == ((97 * base + 98) * base + 99) % mod
    # the algebraic property that motivates it: concatenation composes
    x, y = b"hiv", b"research"
    assert (io.stable_hash(x + y)
            == (io.stable_hash(x) * pow(base, len(y), mod) + io.stable_hash(y)) % mod)
    assert io.stable_hash(b"abc") != io.stable_hash(b"cba")
    assert 0 <= io.stable_hash(b"\xff" * 100) < mod


def test_numbering_path_prefers_results_then_data(tmp_path):
    from src.lib import dms

    with pytest.raises(FileNotFoundError):
        dms.numbering_path(str(tmp_path))
    (tmp_path / "data").mkdir()
    (tmp_path / "data" / "site_numbering_map.csv").write_text("x\n")
    assert dms.numbering_path(str(tmp_path)).endswith("data/site_numbering_map.csv")
    (tmp_path / "results" / "site_numbering").mkdir(parents=True)
    (tmp_path / "results" / "site_numbering" / "site_numbering_map.csv").write_text("x\n")
    assert dms.numbering_path(str(tmp_path)).endswith(
        "results/site_numbering/site_numbering_map.csv")


def test_rank_feature_matrix_is_uniform_per_column():
    U = pd.DataFrame({"rel_sasa": [0.5, 0.1, 0.9, 0.3],
                      "median_effect": [-2.0, 0.0, 1.0, -1.0]},
                     index=[10, 20, 30, 40])
    R = vm.rank_feature_matrix(U)
    assert np.allclose(np.sort(R[:, 0]), [0.25, 0.5, 0.75, 1.0])
    assert np.allclose(np.sort(R[:, 1]), [0.25, 0.5, 0.75, 1.0])


def test_feature_directions_recovers_opposite_signs():
    pos = np.arange(20)
    U = pd.DataFrame({"rel_sasa": -pos.astype(float),
                      "median_effect": pos.astype(float)}, index=pos)
    esc = pd.DataFrame({"ab": pos.astype(float)}, index=pos)
    out = vm.feature_directions(U, esc)
    # escape-hot = high tolerance = low exposure, exactly
    assert out["tolerance"]["mean_auc"] == pytest.approx(1.0)
    assert out["exposure"]["mean_auc"] == pytest.approx(0.0)
    assert out["tolerance"]["n_antibodies"] == 1
