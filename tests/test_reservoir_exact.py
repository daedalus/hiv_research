"""Tests for the exact extinction solution of the reservoir model (Track 2)."""
from __future__ import annotations

import itertools
import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import expm_multiply

from src import reservoir_model as rm

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import reservoir_exact as rex  # noqa: E402

T = rm.Params().lam / rm.Params().dT


def test_q_initial_slope_is_the_loss_rates():
    P = rm.Params(art=rm.ART_BLOCK, edit=0.02)
    slope = rm.extinction_rhs(0.0, np.zeros(3), P, T)
    assert slope == pytest.approx([P.deltaL + P.edit, P.deltaI + P.edit, P.c])


def test_q_pure_death_matches_closed_form():
    # no production, no infection, no reactivation: three independent deaths
    P = rm.Params(p=0.0, art=1.0, r=0.0, lra=0.0, lock=0.0, edit=0.03)
    days = 10.0
    q = rm.extinction_q(P, 1.0e6, days)
    assert q[0] == pytest.approx(1 - math.exp(-(P.deltaL + P.edit) * days))
    assert q[1] == pytest.approx(1 - math.exp(-(P.deltaI + P.edit) * days))
    assert q[2] == pytest.approx(1 - math.exp(-P.c * days))


def test_q_monotone_and_bounded():
    P = rm.Params(art=rm.ART_BLOCK, edit=0.02)
    previous = np.zeros(3)
    for days in (0.1, 1.0, 10.0, 100.0, 730.0):
        q = rm.extinction_q(P, T, days)
        assert np.all(q >= previous - 1e-12)
        assert np.all((q >= 0.0) & (q <= 1.0))
        previous = q


def test_exact_extinction_is_the_product():
    P = rm.Params(art=rm.ART_BLOCK, edit=0.02)
    y0 = (T, 5.0, 2.0, 3.0)
    ex = rm.exact_extinction(P, y0, 30.0)
    q = rm.extinction_q(P, T, 30.0)
    expected = 5 * math.log10(q[0]) + 2 * math.log10(q[1]) + 3 * math.log10(q[2])
    assert ex["log10_p"] == pytest.approx(expected)
    assert ex["p"] == pytest.approx(10 ** expected)
    assert (ex["q_L"], ex["q_I"], ex["q_V"]) == pytest.approx(tuple(q))


def test_exact_extinction_zero_state_is_certain():
    ex = rm.exact_extinction(rm.Params(art=rm.ART_BLOCK), (T, 0.0, 0.0, 0.0), 730.0)
    assert ex["log10_p"] == 0.0 and ex["p"] == 1.0


def test_exact_extinction_underflow_keeps_the_exponent():
    ex = rm.exact_extinction(rm.Params(art=rm.ART_BLOCK),
                             (T, 100.0, 10.0, 10.0), 730.0,
                             volume=rm.VOLUME_ML)
    assert ex["p"] == 0.0                      # 10**log10_p underflows
    assert math.isfinite(ex["log10_p"]) and ex["log10_p"] < -323.0


def test_cure_threshold_rate_inverts_half_cure():
    N, days = 1.0e5, 730.0
    lam = rm.cure_threshold_rate(N, days)
    # pure L-loss extinction at that rate is 50% (Poisson inversion is exact
    # here because exp(-lam*days) is tiny)
    p = math.exp(N * math.log1p(-math.exp(-lam * days)))
    assert p == pytest.approx(0.5, rel=1e-3)
    assert rm.cure_threshold_rate(N * 10, days) > lam
    assert rm.cure_threshold_rate(N, days * 2) < lam
    assert rm.cure_threshold_rate(1.0, days) == 0.0


def test_reservoir_loss_rate_combines_death_edit_reactivation():
    P = rm.Params(deltaL=5e-4, edit=0.02, lock=0.5, r=1e-3, lra=5e-3)
    assert rm.reservoir_loss_rate(P) == pytest.approx(
        5e-4 + 0.02 + 0.5 * (1e-3 + 5e-3))


def test_expected_cure_days_is_harmonic_over_rate():
    P = rm.Params(deltaL=5e-4, edit=0.0, lock=1.0, r=0.0, lra=0.0)
    # one latent cell: H_1 = 1, so the expectation is the exponential mean
    assert rm.expected_cure_days(P, (T, 1.0, 0.0, 0.0)) == pytest.approx(2000.0)
    assert rm.expected_cure_days(P, (T, 0.0, 0.0, 0.0)) == 0.0
    # more cells and faster loss both move the expectation monotonically
    assert rm.expected_cure_days(P, (T, 10.0, 0.0, 0.0)) > 2000.0
    faster = rm.Params(deltaL=5e-4, edit=0.02, lock=1.0)
    assert rm.expected_cure_days(faster, (T, 10.0, 0.0, 0.0)) < 1000.0


def _master_rates(P, T, l, i, v):
    """Hand transcription of the SSA's event rates with T held fixed."""
    beta = (1.0 - P.art) * P.k * T
    return {
        "inf": beta * v,                        # V + T -> L (alpha) or I
        "ld": (P.deltaL + P.edit) * l,          # L -> dead
        "li": (1.0 - P.lock) * (P.r + P.lra) * l,  # L -> I
        "id": (P.deltaI + P.kill_boost + P.edit + P.ab_kill) * i,  # I -> dead
        "iv": P.p * i,                         # I -> V
        "vc": P.c * v,                         # V -> cleared
    }


def _master_extinct(P, T, init, days, cap):
    """Exact P(extinct by ``days``) from the truncated master equation.

    Independent oracle: solves the Markov chain's master equation with
    expm_multiply instead of the product-form ODE. Returns the absorbing
    probability and the mass that leaked past ``cap`` (truncation error).
    """
    states = list(itertools.product(range(cap[0] + 1), range(cap[1] + 1),
                                    range(cap[2] + 1)))
    index = {s: n for n, s in enumerate(states)}
    Q = lil_matrix((len(states), len(states)))
    for s, col in index.items():
        l, i, v = s
        if s == (0, 0, 0):
            continue                            # absorbing
        rr = _master_rates(P, T, l, i, v)
        Q[col, col] = -sum(rr.values())
        moves = [((l - 1, i, v), rr["ld"]), ((l - 1, i + 1, v), rr["li"]),
                 ((l, i - 1, v), rr["id"]), ((l, i, v + 1), rr["iv"]),
                 ((l, i, v - 1), rr["vc"]),
                 ((l + 1, i, v), rr["inf"] * P.alpha),
                 ((l, i + 1, v), rr["inf"] * (1 - P.alpha))]
        for tgt, rate in moves:
            if rate <= 0:
                continue
            if tgt in index:
                Q[index[tgt], col] += rate
            else:
                Q[col, col] -= rate             # leaked past the cap
    p = np.zeros(len(states))
    p[index[tuple(init)]] = 1.0
    pt = expm_multiply(Q.tocsr() * days, p)
    return pt[index[(0, 0, 0)]], 1.0 - pt.sum()


def test_regression_extinction_keeps_surviving_parents():
    # In the SSA, I -> V and V + T -> cell leave the parent in place, so the
    # backward equation carries q_parent * q_child, not q_child. The pre-fix
    # ODE dropped the surviving parent and was exact only in the q_parent = 1
    # limit; the master equation is the exact finite-horizon oracle.
    cases = [
        (rm.Params(p=5.0, c=10.0, art=1.0), (2, 1, 1), 20.0, (6, 4, 12)),
        (rm.Params(p=5.0, c=10.0, art=0.995), (2, 1, 1), 20.0, (6, 4, 12)),
    ]
    for P, init, days, cap in cases:
        T = P.lam / P.dT
        want, leak = _master_extinct(P, T, init, days, cap)
        assert leak < 1e-8                      # truncation is negligible
        q = rm.extinction_q(P, T, days)
        got = q[0] ** init[0] * q[1] ** init[1] * q[2] ** init[2]
        assert got == pytest.approx(want, abs=1e-6)
def test_rank_power_is_two_over_factorial():
    assert rex.rank_power(2) == pytest.approx(1.0)
    assert rex.rank_power(3) == pytest.approx(2 / 6)
    assert rex.rank_power(4) == pytest.approx(2 / 24)
    assert rex.rank_power(5) == pytest.approx(2 / 120)
    assert math.isnan(rex.rank_power(1))


def test_ati_bound_holds_and_is_not_predictive():
    rows = rex.ati_bound_rows()
    assert len(rows) == 2              # only RIO and A5345 have both fields
    assert all(r["bound_holds"] for r in rows)
    # the exact extinction is orders of magnitude below the observed fraction
    assert all(r["exact_log10_p_extinct"] < -3 for r in rows)
    assert all(0 < r["observed_not_rebounded"] < 1 for r in rows)
    # inverting the bound gives a positive lower bound on the reservoir
    assert all(r["implied_min_reservoir"] > 0 for r in rows)
    assert rex.rank_power(len(rows)) > 0.05   # n=2 cannot reject


# ------------------------------------- lognormal reservoir distribution
def test_lognormal_extinction_matches_monte_carlo():
    rng = np.random.default_rng(0)
    m, sigma, q, reps = 2.0, 0.7, 0.6, 400_000
    mu = math.log(m) - 0.5 * sigma * sigma
    draws = rng.lognormal(mu, sigma, reps)
    values = q ** draws
    mc, se = values.mean(), values.std(ddof=1) / math.sqrt(reps)
    assert rm.lognormal_extinction(m, sigma, q) == pytest.approx(mc, abs=4 * se)


def test_lognormal_extinction_degenerate_is_q_power():
    # sigma = 0: L is exactly its mean, so E[q^L] = q^mean
    assert rm.lognormal_extinction(3.0, 0.0, 0.5) == pytest.approx(0.5 ** 3)
    assert rm.lognormal_extinction(0.0, 0.7, 0.5) == 1.0


def test_regression_normal_mgf_is_not_the_lognormal_extinction():
    # exp(mu ln q + sigma^2 ln(q)^2/2) is the MGF of a NORMAL L, not of the
    # lognormal the SSA draws: it is off by 5x here ...
    m, sigma, q = 11.292, 0.7, 0.6651
    mu = math.log(m) - 0.5 * sigma * sigma
    normal_mgf = math.exp(mu * math.log(q) + 0.5 * sigma * sigma * math.log(q) ** 2)
    exact = rm.lognormal_extinction(m, sigma, q)
    assert normal_mgf > 5 * exact
    # ... and near q = 1 it returns a probability above 1, which is impossible
    m2, q2 = 0.293, 0.9913
    mu2 = math.log(m2) - 0.5 * sigma * sigma
    near_one = math.exp(mu2 * math.log(q2) + 0.5 * 0.49 * math.log(q2) ** 2)
    assert near_one > 1
    assert 0.0 < rm.lognormal_extinction(0.293, 0.7, 0.9913) < 1.0


def test_exact_extinction_lognormal_sigma_shifts_only_the_reservoir():
    P = rm.Params(art=rm.ART_BLOCK, edit=0.02)
    y0 = (T, 5.0, 2.0, 3.0)
    days = 730.0
    base = rm.exact_extinction(P, y0, days)
    wide = rm.exact_extinction(P, y0, days, reservoir_sigma=0.7)
    q = rm.extinction_q(P, T, days)
    expected = (math.log10(rm.lognormal_extinction(5.0, 0.7, q[0]))
                + 2 * math.log10(q[1]) + 3 * math.log10(q[2]))
    assert wide["log10_p"] == pytest.approx(expected)
    assert wide["log10_p"] != base["log10_p"]


# ------------------------------------- blind sigma prediction of the SSA
def test_predicted_extinct_sigma_zero_is_deterministic():
    q = np.array([0.5, 0.8, 0.9])
    continuous, rounded = rex.predicted_extinct(3.0, 1.0, 2.0, q, 0.0, draws=1000)
    want = 0.5 ** 3 * 0.8 * 0.9 ** 2
    assert continuous == pytest.approx(want)
    assert rounded == pytest.approx(want)


def test_predicted_extinct_zero_reservoir_is_certain():
    q = np.array([0.5, 0.8, 0.9])
    assert rex.predicted_extinct(0.0, 0.0, 0.0, q, 2.0) == (1.0, 1.0)


def test_holds_respects_interval_and_bounds():
    assert rex.holds(0.5, {"method": "ssa", "ci_lo": 0.4, "ci_hi": 0.6})
    assert not rex.holds(0.7, {"method": "ssa", "ci_lo": 0.4, "ci_hi": 0.6})
    assert rex.holds(0.5, {"method": "bound", "ci_lo": 0.0, "ci_hi": 0.6}) is None


def test_acceptance_needs_all_three_conditions():
    good = ([{"holds": True, "predicted_rounded": 0.5, "ssa_p": 0.5}] * 16
            + [{"holds": None, "predicted_rounded": 0.0, "ssa_p": 0.0}] * 2)
    assert rex.acceptance(good)["accepted"]
    off = [dict(r, predicted_rounded=0.9) for r in good[:8]] + good[8:]
    assert not rex.acceptance(off)["accepted"]      # one cell off by 0.4
    assert not rex.acceptance(good[:10])["accepted"]  # too few measured cells


# ------------------------------------- pre-registered 50% cure threshold
def test_rounded_extinction_sigma_zero_is_q_power():
    assert rex.rounded_extinction(4.0, 0.0, 0.5, draws=100) == pytest.approx(0.5 ** 4)


def test_lognormal_cure_threshold_inverts_the_rounded_probability(monkeypatch):
    days = 730.0
    monkeypatch.setattr(
        rex.rm, "extinction_q",
        lambda P, T, d: np.array([1 - math.exp(-P.deltaL * d), 1.0, 1.0]))
    rate = rex.lognormal_cure_threshold(100.0, days, 0.7)
    q = 1 - math.exp(-rate * days)
    assert rex.rounded_extinction(100.0, 0.7, q) == pytest.approx(0.5, abs=0.01)
    # the fixed-N formula ignores the spread and lands on a different rate
    assert rate != pytest.approx(rex.rm.cure_threshold_rate(100.0, days))


# ------------------------------------- pre-registered master-equation oracle
def test_mixture_weights_sum_and_degenerate_case():
    w_l, w_v, tail_l, tail_v = rex.mixture_weights(2.0, 0.0, 1.0, 6, 12)
    assert w_l[2] == pytest.approx(1.0) and tail_l == 0.0
    assert w_v.sum() + tail_v == pytest.approx(1.0)
    w_l, _, tail_l, _ = rex.mixture_weights(2.0, 0.7, 1.0, 6, 12)
    assert w_l.sum() + tail_l == pytest.approx(1.0)


def test_master_extinction_monotone_and_certain_at_zero():
    P = rm.Params(**rex.ORACLE_PARAMS)
    T = P.lam / P.dT
    M = rex.master_extinction(P, T, 20.0)
    assert M.shape == (rex.ORACLE_CAP[0] + 1, rex.ORACLE_CAP[2] + 1)
    assert np.all(np.diff(M[:, 0]) <= 1e-12)     # more cells, less extinction
    M0 = rex.master_extinction(P, T, 20.0, i0=0)
    assert M0[0, 0] == pytest.approx(1.0, abs=1e-9)  # starting absorbed


# ------------------------------------- pre-registered extinction-time check
def test_lognormal_draws_degenerate():
    assert np.all(rex.lognormal_draws(3.0, 0.0, draws=10) == 3.0)
    assert np.all(rex.lognormal_draws(0.0, 0.7, draws=10) == 0.0)


def test_extinction_time_cdf_matches_horizon_probability():
    latent = rex.lognormal_draws(30.0, 0.7, seed=0)
    rate = 0.005
    q = 1 - math.exp(-rate * rm.CURE_DAYS)
    assert rex.extinction_time_cdf(rm.CURE_DAYS, latent, rate) == pytest.approx(
        rex.rounded_extinction(30.0, 0.7, q, seed=0))
    values = [rex.extinction_time_cdf(t, latent, rate)
              for t in (1.0, 10.0, 100.0, rm.CURE_DAYS)]
    assert values == sorted(values)                  # monotone in time
    assert rex.extinction_time_cdf(0.0, latent, rate) == 0.0


def test_predicted_extinction_quantiles_are_ordered():
    quantiles, rate, horizon = rex.predicted_extinction_quantiles()
    assert 0 < horizon < 1
    assert 0 <= quantiles[0] <= quantiles[1] <= quantiles[2] <= rm.CURE_DAYS
    assert rate > 0


# ------------------------------------- other reservoir distributions
def test_poisson_extinction_is_the_pgf():
    assert rm.poisson_extinction(0.0, 0.5) == 1.0
    assert rm.poisson_extinction(1.0, 0.5) == pytest.approx(math.exp(-0.5))
    assert rm.poisson_extinction(2.0, 0.3) == pytest.approx(math.exp(-2.0 * 0.7))


def test_gamma_extinction_is_the_laplace_transform():
    # shape 1 (exponential, scale 2): E[q^L] = 1/(1 - 2 ln q)
    q = 0.5
    assert rm.gamma_extinction(1.0, 2.0, q) == pytest.approx(1 / (1 - 2 * math.log(q)))
    # concentrated limit: Gamma(k, m/k) -> m, so E[q^L] -> q^m
    assert rm.gamma_extinction(1e7, 2.0 / 1e7, 0.5) == pytest.approx(0.5 ** 2, rel=1e-6)


def test_gamma_weights_are_a_distribution():
    w_l, w_v, tail_l, tail_v = rex.mixture_weights(2.0, 0.7, 1.0, 6, 12, kind="gamma")
    assert w_l.sum() + tail_l == pytest.approx(1.0)
    assert w_v.sum() + tail_v == pytest.approx(1.0)
    assert (w_l >= 0).all()
