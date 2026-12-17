"""Tests for the statistical validation toolkit ported from fuzzer-new.

Covers the exact paired tests, permutation p-values and power bounds in
``src/lib/stats.py``, the attribution / ensemble comparison in
``src/lib/validation.py``, the screening designs in ``src/lib/design.py`` and
the empirical-Bayes estimators (``modeling.beta_binomial_blup``,
``stats.dm_alpha``).

Every statistical test uses a seeded RNG and asserts a value, never "retry
until it looks significant"; the deterministic assertions double as controls.
"""
from __future__ import annotations

import numpy as np
import pytest
from scipy import stats as sps
from scipy.stats import binom

from src.lib import design, modeling, stats, validation


# ------------------------------------------------------------ exact tests
def test_exact_mcnemar_matches_bruteforce_binomial():
    # independent reference: enumerate the binomial null of the discordant pairs
    for b, c in [(0, 5), (1, 9), (3, 3), (2, 7), (0, 0)]:
        n, k = b + c, min(b, c)
        ref = 1.0
        if n:
            ref = min(1.0, 2 * sum(binom.pmf(i, n, 0.5) for i in range(k + 1)))
        assert stats.exact_mcnemar(b, c) == pytest.approx(ref)


def test_exact_mcnemar_control_on_itself():
    # symmetric discordance carries no evidence, whichever side is larger
    for b in range(6):
        assert stats.exact_mcnemar(b, b) == pytest.approx(1.0)


def test_wilcoxon_matches_scipy_exact():
    x = np.array([1.2, -0.5, 2.3, 0.8, -1.1, 3.0, -2.2, 0.4])
    _, p = stats.wilcoxon_signed_rank(x)
    assert p == pytest.approx(sps.wilcoxon(x, method="exact").pvalue, rel=1e-9)


def test_wilcoxon_zeros_are_dropped():
    # a zero difference carries no sign; adding zeros must not change the p
    x = np.array([1.0, -2.0, 3.0, 0.5])
    _, p = stats.wilcoxon_signed_rank(x)
    _, p_zero = stats.wilcoxon_signed_rank(np.append(x, [0.0, 0.0]))
    assert p == pytest.approx(p_zero)


def test_wilcoxon_control_on_itself():
    # x vs x: every difference is zero -> no evidence, p = 1
    x = np.array([3.0, -1.0, 2.0, 0.5])
    _, p = stats.wilcoxon_signed_rank(x - x)
    assert p == 1.0


def test_wilcoxon_approximation_agrees_with_scipy():
    rng = np.random.default_rng(0)
    x = rng.normal(size=40)  # n > EXACT_MAX_N takes the normal path
    _, p = stats.wilcoxon_signed_rank(x)
    ref = sps.wilcoxon(x, method="approx", correction=False).pvalue
    assert p == pytest.approx(ref, abs=0.02)


def test_wilcoxon_adversarial_inputs():
    # empty and single sample: no ranking evidence, never a divide-by-zero
    assert stats.wilcoxon_signed_rank([])[1] == 1.0
    assert 0.0 < stats.wilcoxon_signed_rank([2.0])[1] <= 1.0
    # all |x| tied: average ranks, exact null still a subset sum
    _, p = stats.wilcoxon_signed_rank([1.0, -1.0, 1.0, -1.0])
    assert p == pytest.approx(1.0)


# ------------------------------------------------------ permutation p-values
def test_permutation_auc_p_separated_and_null():
    y = np.array([1] * 20 + [0] * 20)
    perfect = np.concatenate([np.arange(20) + 10, np.arange(20)])
    assert stats.permutation_auc_p(perfect, y, n_perm=500, seed=0) < 0.01

    rng = np.random.default_rng(1)
    assert stats.permutation_auc_p(rng.normal(size=40), y, n_perm=500, seed=0) > 0.05


def test_permutation_auc_p_is_rank_invariant():
    # a monotone transform of the scores cannot change the ranks or the p
    y = np.array([1, 1, 0, 0, 1, 0])
    s = np.array([0.1, 0.5, 0.2, 0.9, 0.4, 0.3])
    p = stats.permutation_auc_p(s, y, n_perm=200, seed=3)
    assert stats.permutation_auc_p(np.exp(5 * s), y, n_perm=200, seed=3) == pytest.approx(p)


def test_permutation_auc_p_adversarial():
    # one class only: AUC undefined -> nan, not a fake p
    assert np.isnan(stats.permutation_auc_p([1.0, 2.0], [1, 1]))
    # constant scores: a tie is never evidence against the null
    assert stats.permutation_auc_p([1.0, 1.0, 1.0, 1.0], [1, 0, 0, 1]) == pytest.approx(1.0)


# ------------------------------------------------------------- power bounds
def test_sign_test_power_anchors():
    # at the null the rejection rate is at most alpha (discreteness makes it less)
    assert 0.0 < stats.sign_test_power(0.5, 20) <= 0.05
    assert stats.sign_test_power(1.0, 10) == pytest.approx(1.0)
    # 7 antibodies cannot resolve a 70% per-antibody win rate
    assert stats.sign_test_power(0.7, 7) < 0.1
    assert stats.sign_test_power(0.7, 30) > stats.sign_test_power(0.7, 7)
    # an effect equal to the null is never more detectable than the null
    assert stats.sign_test_power(0.4, 20) <= stats.sign_test_power(0.5, 20)


def test_sign_test_p_matches_binomial_tail():
    for k, n in [(7, 7), (6, 7), (4, 5), (10, 10)]:
        assert stats.sign_test_p(k, n) == pytest.approx(binom.sf(k - 1, n, 0.5))


# ------------------------------------------------------ feature attribution
def _toy_features(seed: int = 0):
    rng = np.random.default_rng(seed)
    y = np.array([0, 1] * 30)
    good = y + rng.normal(scale=0.3, size=60)
    bad = rng.normal(size=60)
    return {"good": good, "bad": bad}, y


def test_feature_table_reports_auc_p_q():
    scores, y = _toy_features()
    tab = validation.feature_table(scores, y, n_perm=300, seed=0)
    assert list(tab.columns) == ["feature", "auc", "p", "q"]
    row = tab.set_index("feature")
    assert row.loc["good", "auc"] > 0.8
    assert row.loc["good", "q"] < 0.05
    assert row.loc["bad", "p"] > 0.05


def test_feature_table_aborts_when_the_rank_control_fails(monkeypatch):
    # an AUC that depends on the score values, not just their order, is broken;
    # the rank-invariance control must refuse to print numbers from it
    monkeypatch.setattr(validation.stats, "rank_auc", lambda a, b: float(np.mean(a)))
    scores, y = _toy_features()
    with pytest.raises(RuntimeError, match="rank"):
        validation.feature_table(scores, y, n_perm=50, seed=0)


def test_feature_table_adversarial_one_class():
    # no labels to rank against: every p is nan, nothing raises
    tab = validation.feature_table({"a": [0.0, 1.0, 2.0]}, np.zeros(3, dtype=int), n_perm=10)
    assert np.isnan(tab.loc[0, "p"])


# ------------------------------------------------------ ensemble comparison
def test_ensemble_additive_beats_product_when_features_disagree():
    rng = np.random.default_rng(4)
    groups = np.repeat(np.arange(4), 50)
    y = rng.integers(0, 2, size=200)
    a = 2.0 * y + rng.normal(scale=1.0, size=200)
    b = -2.0 * y + rng.normal(scale=1.0, size=200)  # anti-predictive
    out = validation.ensemble_table({"a": a, "b": b}, y, groups)
    assert out["auc_additive"].mean() > out["auc_product"].mean()


def test_ensemble_loo_sign_is_learned_not_fitted():
    # b is anti-predictive in every group, so its held-out sign must be -1
    rng = np.random.default_rng(5)
    groups = np.repeat(np.arange(3), 40)
    y = rng.integers(0, 2, size=120)
    b = -3.0 * y + rng.normal(scale=0.5, size=120)
    signs = validation.loo_signs({"b": b}, y, groups)
    assert np.all(signs["b"] == -1)


def test_ensemble_adversarial_single_group():
    # with one group there is nothing to learn signs from: refuse
    with pytest.raises(ValueError, match="group"):
        validation.ensemble_table({"a": np.arange(10.0)}, np.array([0, 1] * 5),
                                  np.zeros(10, dtype=int))


# ------------------------------------------------------- screening designs
def test_hadamard_orthogonality():
    for n in (1, 2, 4, 8, 12, 16, 20, 24, 32):
        H = design.hadamard(n)
        assert H.shape == (n, n)
        assert set(np.unique(H)) <= {-1, 1}
        if n > 1:
            assert set(np.unique(H)) == {-1, 1}
        assert np.array_equal(H @ H.T, n * np.eye(n, dtype=int))


def test_screen_recovers_main_effects():
    factors = {"x1": (0.0, 1.0), "x2": (0.0, 1.0), "x3": (0.0, 1.0)}

    def run(cfg):
        return 3.0 * cfg["x1"] - 2.0 * cfg["x2"] + 0.0 * cfg["x3"]

    ranked = design.screen(factors, run, fold=True)
    effects = dict(ranked)
    assert [name for name, _ in ranked][:2] == ["x1", "x2"]
    assert effects["x1"] == pytest.approx(3.0)
    assert effects["x2"] == pytest.approx(-2.0)
    assert effects["x3"] == pytest.approx(0.0, abs=1e-12)


def test_screen_null_control_is_zero():
    # a constant response carries no main effect at all
    ranked = design.screen({"a": (0.0, 1.0), "b": (0.0, 1.0)}, lambda cfg: 5.0)
    assert all(e == pytest.approx(0.0) for _, e in ranked)


def test_screen_adversarial_too_many_factors():
    # folds run both half-designs: 2 * order runs, order >= k + 1
    factors = {f"x{i}": (0.0, 1.0) for i in range(11)}
    calls = []

    def run(cfg):
        calls.append(cfg)
        return sum(cfg.values())

    ranked = design.screen(factors, run, fold=True)
    assert len(calls) == len(set(map(str, calls)))  # every run distinct
    assert len(ranked) == 11


# --------------------------------------------- empirical-Bayes estimators
def test_blup_shrinks_the_thin_unit_more():
    # 20 thick units at 0.5 plus one thin extreme unit: the thin one moves a lot
    succ = np.array([9.0] + [500.0] * 20)
    n = np.array([10.0] + [1000.0] * 20)
    fit = modeling.beta_binomial_blup(succ, n)
    assert fit.ok
    assert abs(fit.rate[0] - 0.9) > 0.3
    assert abs(fit.rate[1] - 0.5) < 0.01


def test_blup_identical_rates_stay_put():
    # control on itself: no dispersion -> prior at its ceiling, rates unchanged
    succ, n = np.array([10.0, 30.0, 60.0]), np.array([100.0, 300.0, 600.0])
    fit = modeling.beta_binomial_blup(succ, n)
    assert np.allclose(fit.rate, 0.1)
    assert fit.m == modeling.POOL_MAX_STRENGTH


def test_blup_recovers_prior_strength():
    rng = np.random.default_rng(0)
    mu, m, units, depth = 0.3, 20.0, 400, 60
    p = rng.beta(m * mu, m * (1 - mu), size=units)
    succ = rng.binomial(depth, p).astype(float)
    fit = modeling.beta_binomial_blup(succ, np.full(units, float(depth)))
    assert fit.mu == pytest.approx(mu, abs=0.05)
    assert 5.0 < fit.m < 80.0


def test_blup_adversarial_undefined_fits():
    # one unit: no group to estimate dispersion from -> raw rate, flagged
    fit = modeling.beta_binomial_blup([3.0], [10.0])
    assert not fit.ok
    assert fit.rate[0] == pytest.approx(0.3)
    # all rates at the boundary: mu is 0/1, no Beta prior exists
    fit = modeling.beta_binomial_blup([0.0, 0.0], [5.0, 7.0])
    assert not fit.ok
    # no evidence at all: nothing is estimable, nan is the honest answer
    fit = modeling.beta_binomial_blup([1.0, 2.0], [0.0, 0.0])
    assert not fit.ok
    assert np.isnan(fit.rate).all()


def test_dm_alpha_boundaries():
    peaked = stats.dm_alpha([[10, 0, 0, 0]] * 5, 4)
    flat = stats.dm_alpha([[1, 1, 1, 1]] * 5, 4)
    assert peaked < 1e-3
    assert flat > 1e3


def test_dm_alpha_orders_peaked_below_flat():
    rng = np.random.default_rng(0)
    peaked = rng.multinomial(40, [0.7, 0.2, 0.07, 0.03], size=100)
    flat = rng.multinomial(40, [0.25] * 4, size=100)
    assert stats.dm_alpha(peaked, 4) < stats.dm_alpha(flat, 4)


def test_dm_alpha_recovers_a_known_concentration():
    rng = np.random.default_rng(1)
    alpha, k, n_rows, depth = 2.0, 4, 400, 50
    p = rng.dirichlet(np.full(k, alpha), size=n_rows)
    rows = np.array([rng.multinomial(depth, pi) for pi in p])
    hat = stats.dm_alpha(rows, k)
    assert 0.8 < hat < 4.0


def test_dm_alpha_adversarial_inputs():
    # nothing to fit: the passed alpha comes back unchanged
    assert stats.dm_alpha([], 4, alpha=1.5) == 1.5
    assert stats.dm_alpha([[0, 0, 0, 0]], 4, alpha=1.5) == 1.5
    # one category is not a Dirichlet-Multinomial
    assert stats.dm_alpha([[3, 0]], 1, alpha=0.7) == 0.7
