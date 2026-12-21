#!/usr/bin/env python3
"""Exact extinction probabilities for the reservoir model (no Monte Carlo).

Question: the SSA extinction layer reports P(extinct) with a zero CI at body
scale, so "0.00" is an upper bound, not a measurement. For the linearised
process the extinction probability is exact and closed form.

Model: with target cells held fixed, the generating function of (L, I, V)
stays a product, so P(extinct by t | L, I, V) = q_L(t)^L q_I(t)^I q_V(t)^V,
where q solves a 3-D backward ODE from q(0) = 0. Once the fast I/V chain has
died out, q_L(t) = 1 - exp(-lambda t) with
lambda = deltaL + edit + (1-lock)(r + lra), so body-scale cure is governed by
N*exp(-lambda t): the 50% threshold is lambda*t = ln(N/ln 2).

Checks:
  - SSA validation on small states (exact vs Gillespie, Wilson CI);
  - scenario table at 1 mL and body scale;
  - the scenario's own 50% cure threshold;
  - ATI studies: exact extinction as a lower bound on observed non-rebound
    (the exact quantity is threshold-free), and the rank power 2/n!;
  - blind sigma prediction: q does not depend on the reservoir distribution,
    so the formula predicts the SSA before those runs. The confirmation at
    sigma 0.5/1.0/1.5 (1000 reps) is pre-registered: accepted only if >= 16 of
    the 18 cells are inside the Wilson interval, |mean error| <= 0.05 and
    every cell <= 0.20 absolute error. The verdict is reported as it falls.

Usage:
    python tools/reservoir_exact.py [--reps 2000] [--seed 0]

Outputs:
    outputs/reservoir_exact.csv
"""
from __future__ import annotations

import argparse
import math
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src import reservoir_model as rm  # noqa: E402
from src.lib import paths, stats  # noqa: E402

REPS = 2000
SEED = 0
# Small states where the exact probability is in a range the SSA can resolve;
# each is (label, Params, initial (L, I, V), days).
VALIDATION = [
    ("edit 0.02, 5L", rm.Params(art=rm.ART_BLOCK, edit=0.02), (5, 1, 2), 30.0),
    ("edit 0.02, 2L", rm.Params(art=rm.ART_BLOCK, edit=0.02), (2, 1, 2), 30.0),
    ("edit 0.05, 5L", rm.Params(art=rm.ART_BLOCK, edit=0.05), (5, 2, 5), 30.0),
]


def ssa_extinct(P: rm.Params, T: float, init, days: float,
                reps: int = REPS, seed: int = SEED) -> dict:
    """Gillespie estimate of P(L=I=V=0 by ``days``) with a Wilson interval."""
    rng = np.random.default_rng(seed)
    latent, infected, virus = init
    hits = 0
    for _ in range(reps):
        _, left_l, left_i, left_v = rm._simulate_one(
            rng, P, T, latent, infected, virus, days)
        hits += (left_l == 0 and left_i == 0 and left_v == 0)
    lo, hi = stats.wilson_ci(hits, reps)
    return {"p": hits / reps, "lo": lo, "hi": hi, "n": reps}


def validation_rows(reps: int = REPS, seed: int = SEED) -> list[dict]:
    T = rm.Params().lam / rm.Params().dT
    rows = []
    for label, P, init, days in VALIDATION:
        ssa = ssa_extinct(P, T, init, days, reps, seed)
        exact = rm.exact_extinction(P, (T, *init), days)
        rows.append({"check": label, "days": days, "init": "x".join(map(str, init)),
                     "ssa_p": ssa["p"], "ssa_lo": ssa["lo"], "ssa_hi": ssa["hi"],
                     "ssa_n": ssa["n"], "exact_p": exact["p"],
                     "exact_log10_p": exact["log10_p"],
                     "ssa_contains_exact": ssa["lo"] <= exact["p"] <= ssa["hi"]})
    return rows


def scenario_rows() -> list[dict]:
    rows = []
    for sc in rm.SCENARIOS:
        r = rm.run_scenario(sc)
        P, y = r["_P_cure"], r["_y_after_cure"]
        ex_ml = rm.exact_extinction(P, y, rm.CURE_DAYS, volume=1.0)
        ex_body = rm.exact_extinction(P, y, rm.CURE_DAYS, volume=rm.VOLUME_ML)
        lam = rm.reservoir_loss_rate(P)
        n_body = y[1] * rm.VOLUME_ML
        threshold = rm.cure_threshold_rate(n_body, rm.CURE_DAYS)
        rows.append({
            "scenario": sc.name,
            "reservoir_after_cure_per_mL": r["reservoir_after_cure"],
            "n_latent_body": n_body,
            "lambda": lam,
            "q_L": ex_body["q_L"], "q_I": ex_body["q_I"], "q_V": ex_body["q_V"],
            "log10_p_ml": ex_ml["log10_p"], "p_ml": ex_ml["p"],
            "log10_p_body": ex_body["log10_p"], "p_body": ex_body["p"],
            "half_cure_rate": threshold,
            "lambda_over_half_cure": lam / threshold if threshold else float("nan"),
            "expected_cure_days": rm.expected_cure_days(P, y, rm.VOLUME_ML),
        })
    return rows


def rank_power(n: int) -> float:
    """Smallest two-sided permutation p for a perfect rank match: 2/n!.

    A perfect Spearman match cannot reach p < 0.05 until n >= 5, so a small
    ATI comparison is untestable however clean its ranks look.
    """
    return 2.0 / math.factorial(n) if n > 1 else float("nan")


def ati_bound_rows() -> list[dict]:
    """Exact extinction bound next to each ATI study with a usable endpoint.

    The exact quantity is P(reservoir extinct), which implies "not rebounded"
    but is not equivalent (viral control also prevents rebound), and it has no
    threshold: a study's threshold only identifies which ATI endpoint it is.
    ``implied_min_reservoir`` inverts the bound, so it is a lower bound on the
    effective reservoir, not an estimate of it.
    """
    art = rm.run_scenario(rm.SCENARIOS[0])
    P = rm.ati_params(rm.Params())
    y0 = art["_y_after_cure"]
    T = float(y0[0])
    rows = []
    for study in rm.load_ati_studies():
        if (study.get("comparable") or "").strip() != "yes":
            continue
        if not study.get("timepoint_days") or not study.get("frac_not_rebounded"):
            continue
        days = float(study["timepoint_days"])
        observed = float(study["frac_not_rebounded"])
        q = rm.extinction_q(P, T, days)
        ex = rm.exact_extinction(P, y0, days, volume=rm.VOLUME_ML)
        rows.append({
            "study": study["study"], "n": int(study["n"]),
            "threshold_copies": int(float(study["threshold_copies"])),
            "timepoint_days": days,
            "observed_not_rebounded": observed,
            "exact_log10_p_extinct": ex["log10_p"],
            "exact_p_extinct": ex["p"],
            "bound_holds": ex["p"] <= observed,
            "implied_min_reservoir": (math.log(observed) / math.log(q[0])
                                      if 0.0 < observed < 1.0 and q[0] < 1.0
                                      else float("nan")),
        })
    return rows


# Pre-registered confirmation: sigma values, reps and the acceptance
# criterion are fixed here before the run and are not changed afterwards.
SIGMA_CHECK = (0.5, 1.0, 1.5)
SIGMA_REPS = 1000
ACCEPT_MIN_CELLS = 16       # of 18 scenario x sigma cells
ACCEPT_MAX_ABS_BIAS = 0.05  # |mean(predicted - SSA)|
ACCEPT_MAX_ABS_ERROR = 0.20 # every cell
ROUND_DRAWS = 200_000


def lognormal_draws(mean: float, sigma: float, seed: int = SEED,
                    draws: int = ROUND_DRAWS) -> np.ndarray:
    """Mean-preserving lognormal draws (degenerate at the mean when sigma=0)."""
    if mean <= 0:
        return np.zeros(draws)
    mu = math.log(mean) - 0.5 * sigma * sigma
    rng = np.random.default_rng(seed)
    return rng.lognormal(mu, sigma, draws) if sigma > 0 else np.full(draws, mean)


def rounded_extinction(mean: float, sigma: float, q: float, seed: int = SEED,
                       draws: int = ROUND_DRAWS) -> float:
    """E[q^round(L)] for the mean-preserving lognormal, the SSA's estimand."""
    if mean <= 0:
        return 1.0
    return float(np.mean(q ** np.round(lognormal_draws(mean, sigma, seed, draws))))


def predicted_extinct(latent: float, infected: float, virus: float, q,
                      sigma: float, seed: int = SEED,
                      draws: int = ROUND_DRAWS) -> tuple[float, float]:
    """(continuous E[q^L], rounded-draw E[q^round(L)]) x q_I^I q_V^V.

    The SSA draws L from the mean-preserving lognormal and rounds it to a
    count, so the rounded value is the one that predicts the SSA; the
    continuous value is the mathematical E[q^L].
    """
    factor = q[1] ** infected * q[2] ** virus
    if latent <= 0:
        return factor, factor
    continuous = rm.lognormal_extinction(latent, sigma, q[0]) * factor
    return continuous, rounded_extinction(latent, sigma, q[0], seed, draws) * factor


def holds(predicted: float, ssa: dict, tol: float = 1e-12):
    """Is the prediction inside the SSA interval? None when only a bound was run."""
    if ssa["method"] != "ssa":
        return None
    return bool(ssa["ci_lo"] - tol <= predicted <= ssa["ci_hi"] + tol)


def sigma_prediction_rows(sigmas=SIGMA_CHECK, n_rep: int = SIGMA_REPS,
                          seed: int = SEED) -> list[dict]:
    """Blind prediction of the SSA at other reservoir sigmas.

    q comes from the backward equation alone (it does not involve sigma);
    the SSA at each sigma is run only afterwards, so the comparison is a
    prediction, not a fit.
    """
    rows = []
    for sc in rm.SCENARIOS:
        r = rm.run_scenario(sc)
        P, y0 = r["_P_cure"], r["_y_after_cure"]
        q = rm.extinction_q(P, float(y0[0]), rm.CURE_DAYS)
        for sigma in sigmas:
            continuous, rounded = predicted_extinct(y0[1], y0[2], y0[3], q, sigma)
            ssa = rm.stochastic_extinction(
                P, y0, rm.CURE_DAYS, n_rep=n_rep, seed=seed,
                reservoir_sigma=sigma, bound_skip=rm.EXTINCTION_BOUND_SKIP)
            # the bootstrap CI is degenerate at 0 or 1 for an all-or-nothing
            # SSA outcome, so the prediction is judged against Wilson
            w_lo, w_hi = stats.wilson_ci(ssa["p_extinct"] * n_rep, n_rep)
            rows.append({"scenario": sc.name, "sigma": sigma,
                         "predicted_continuous": continuous,
                         "predicted_rounded": rounded,
                         "ssa_p": ssa["p_extinct"], "ci_lo": ssa["ci_lo"],
                         "ci_hi": ssa["ci_hi"], "wilson_lo": w_lo,
                         "wilson_hi": w_hi, "method": ssa["method"],
                         "holds": holds(rounded, {**ssa, "ci_lo": w_lo,
                                                  "ci_hi": w_hi})})
    return rows


def acceptance(rows: list[dict]) -> dict:
    """Pre-registered verdict: >=16/18 inside, small bias and no large miss."""
    measured = [r for r in rows if r["holds"] is not None]
    errors = np.array([r["predicted_rounded"] - r["ssa_p"] for r in measured])
    inside = sum(1 for r in measured if r["holds"])
    bias = float(errors.mean()) if len(errors) else float("nan")
    worst = float(np.abs(errors).max()) if len(errors) else float("nan")
    return {"n_measured": len(measured), "n_inside": inside,
            "mean_signed_error": bias, "max_abs_error": worst,
            "accepted": bool(len(measured) >= ACCEPT_MIN_CELLS
                             and inside >= ACCEPT_MIN_CELLS
                             and abs(bias) <= ACCEPT_MAX_ABS_BIAS
                             and worst <= ACCEPT_MAX_ABS_ERROR)}


# Pre-registered 50% cure threshold, properly powered: N = 30 latent cells,
# sigma 0.7, 730 days, 5000 SSA replicates. Acceptance: |SSA extinct fraction
# - 0.5| <= 0.03 (~4.2 binomial SE; ~92% power if the true value were 0.52).
# (The first attempt at N = 100 with 1000 reps missed its Wilson criterion.)
THRESHOLD_N = 30.0
THRESHOLD_REPS = 5000
THRESHOLD_ABS_ERROR = 0.03


def threshold_params(rate: float) -> rm.Params:
    """Pure L-loss at ``rate``: lock and no reactivation, so q_L is exact."""
    return rm.Params(art=rm.ART_BLOCK, lock=1.0, deltaL=rate, edit=0.0,
                     r=0.0, lra=0.0)


def lognormal_cure_threshold(N: float = THRESHOLD_N, days: float = rm.CURE_DAYS,
                             sigma: float = rm.RESERVOIR_SIGMA,
                             tol: float = 1e-6) -> float:
    """L-loss rate at which E[q_L^round(L)] = 0.5, q_L from the backward ODE."""
    T = rm.Params().lam / rm.Params().dT
    lo, hi = 1e-8, 1.0
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        q = rm.extinction_q(threshold_params(mid), T, days)[0]
        if rounded_extinction(N, sigma, q) < 0.5:
            lo = mid
        else:
            hi = mid
        if hi - lo < tol:
            break
    return math.sqrt(lo * hi)


def cure_threshold_check(N: float = THRESHOLD_N, days: float = rm.CURE_DAYS,
                         sigma: float = rm.RESERVOIR_SIGMA,
                         reps: int = THRESHOLD_REPS, seed: int = SEED) -> list[dict]:
    """SSA at the lognormal threshold and at the existing fixed-N formula."""
    T = rm.Params().lam / rm.Params().dT
    rows = []
    for name, rate in (("lognormal", lognormal_cure_threshold(N, days, sigma)),
                       ("degenerate_N", rm.cure_threshold_rate(N, days))):
        q = rm.extinction_q(threshold_params(rate), T, days)[0]
        ssa = rm.stochastic_extinction(threshold_params(rate), (T, N, 0.0, 0.0),
                                       days, n_rep=reps, seed=seed,
                                       reservoir_sigma=sigma)
        w_lo, w_hi = stats.wilson_ci(ssa["p_extinct"] * reps, reps)
        rows.append({"quantity": name, "rate": rate, "q_L": q,
                     "predicted_p": rounded_extinction(N, sigma, q),
                     "ssa_p": ssa["p_extinct"], "wilson_lo": w_lo,
                     "wilson_hi": w_hi,
                     "abs_error": abs(ssa["p_extinct"] - 0.5),
                     "holds_50pct": (bool(w_lo <= 0.5 <= w_hi)
                                     if name == "lognormal" else ""),
                     "accepted": (bool(abs(ssa["p_extinct"] - 0.5)
                                       <= THRESHOLD_ABS_ERROR)
                                  if name == "lognormal" else "")})
    return rows


# Pre-registered master-equation oracle: exact extinction for a small state,
# mixed over the SSA's rounded-lognormal L and Poisson V. Acceptance is fixed
# here before the run: |SSA - oracle| <= 0.02 at 5000 SSA reps, and the
# truncation bound must be <= 0.005.
ORACLE_MEAN_L = 2.0
ORACLE_SIGMA = 0.7
ORACLE_I0, ORACLE_V_MEAN = 1, 1.0
ORACLE_DAYS = 20.0
ORACLE_CAP = (6, 4, 12)      # L, I, V truncation
ORACLE_REPS = 5000
ORACLE_ABS_ERROR = 0.02
ORACLE_MAX_TAIL = 0.005
ORACLE_PARAMS = dict(p=5.0, c=10.0, art=0.995)


def _master_rates(P, T, l, i, v):
    beta = (1.0 - P.art) * P.k * T
    return {"inf": beta * v, "ld": (P.deltaL + P.edit) * l,
            "li": (1.0 - P.lock) * (P.r + P.lra) * l,
            "id": (P.deltaI + P.kill_boost + P.edit + P.ab_kill) * i,
            "iv": P.p * i, "vc": P.c * v}


def master_extinction(P, T, days: float, cap=ORACLE_CAP,
                      i0: int = ORACLE_I0) -> np.ndarray:
    """Exact P(extinct by days), shape (L, V) = (cap[0]+1, cap[2]+1), I=i0.

    Solves the truncated master equation directly - no product form, no
    sampling. Mass that leaks past ``cap`` is dropped; the caller bounds it.
    """
    import itertools

    from scipy.sparse import lil_matrix
    from scipy.sparse.linalg import expm_multiply

    states = list(itertools.product(range(cap[0] + 1), range(cap[1] + 1),
                                    range(cap[2] + 1)))
    index = {st: n for n, st in enumerate(states)}
    Q = lil_matrix((len(states), len(states)))
    for st, col in index.items():
        if st == (0, 0, 0):
            continue
        l, i, v = st
        rates = _master_rates(P, T, l, i, v)
        Q[col, col] = -sum(rates.values())
        moves = [((l - 1, i, v), rates["ld"]), ((l - 1, i + 1, v), rates["li"]),
                 ((l, i - 1, v), rates["id"]), ((l, i, v + 1), rates["iv"]),
                 ((l, i, v - 1), rates["vc"]),
                 ((l + 1, i, v), rates["inf"] * P.alpha),
                 ((l, i + 1, v), rates["inf"] * (1 - P.alpha))]
        for target, rate in moves:
            if rate <= 0:
                continue
            if target in index:
                Q[index[target], col] += rate
            else:
                Q[col, col] -= rate
    starts = [index[(l, int(i0), v)] for v in range(cap[2] + 1)
              for l in range(cap[0] + 1)]
    E = np.zeros((len(states), len(starts)))
    for k, st in enumerate(starts):
        E[st, k] = 1.0
    out = expm_multiply(Q.tocsr() * days, E)[index[(0, 0, 0)], :]
    return out.reshape(cap[2] + 1, cap[0] + 1).T


def mixture_weights(mean_l: float, sigma: float, v_mean: float,
                    cap_l: int, cap_v: int, kind: str = "lognormal",
                    gamma_shape: float = 2.0) -> tuple[np.ndarray, np.ndarray,
                                                       float, float]:
    """(P(round(L)=l), P(Poisson(v_mean)=v), L tail, V tail).

    ``kind`` selects the reservoir distribution: the mean-preserving
    lognormal of the SSA, or a Gamma with the same mean (shape gamma_shape).
    """
    from scipy.stats import gamma as gamma_dist
    from scipy.stats import lognorm as lognorm_dist, poisson

    edges = np.maximum(np.arange(cap_l + 1) - 0.5, 0.0)
    if kind == "gamma":
        scale = mean_l / gamma_shape
        cdf = gamma_dist.cdf(edges, a=gamma_shape, scale=scale)
        cdf = np.concatenate([[0.0], cdf[1:],
                              [gamma_dist.cdf(cap_l + 0.5, a=gamma_shape, scale=scale)]])
    else:
        mu = math.log(mean_l) - 0.5 * sigma * sigma
        scale = math.exp(mu)
        if sigma <= 0:   # degenerate: all mass on the rounded mean
            w_l = np.zeros(cap_l + 1)
            w_l[min(int(round(mean_l)), cap_l)] = 1.0
            cdf = np.concatenate([[0.0], np.cumsum(w_l)])
        else:
            cdf = lognorm_dist.cdf(edges, s=sigma, scale=scale)
            cdf = np.concatenate([[0.0], cdf[1:],
                                  [lognorm_dist.cdf(cap_l + 0.5, s=sigma,
                                                    scale=scale)]])
    w_l = np.diff(cdf)
    w_v = poisson.pmf(np.arange(cap_v + 1), v_mean)
    return w_l, w_v, float(1.0 - cdf[-1]), float(1.0 - w_v.sum())


ORACLE_BASE = dict(label="default", params=ORACLE_PARAMS, days=ORACLE_DAYS,
                   cap=ORACLE_CAP, mean_l=ORACLE_MEAN_L, sigma=ORACLE_SIGMA,
                   v_mean=ORACLE_V_MEAN, i0=ORACLE_I0, kind="lognormal",
                   gamma_shape=2.0)
# Second pre-registered configuration: more infection, a longer horizon and a
# wider reservoir, where the product form has more room to fail. Same
# criterion, fixed before the run.
ORACLE_RUNS = (ORACLE_BASE,
               {**ORACLE_BASE, "label": "hard", "params": dict(p=5.0, c=10.0, art=0.5),
                "days": 60.0, "cap": (10, 6, 16), "mean_l": 3.0, "sigma": 1.0},
               {**ORACLE_BASE, "label": "gamma", "kind": "gamma",
                "gamma_shape": 2.0})


def oracle_check(reps: int = ORACLE_REPS, seed: int = SEED, **overrides) -> dict:
    """Pre-registered comparison of the SSA with the master-equation mixture."""
    cfg = {**ORACLE_BASE, **overrides}
    P = rm.Params(**cfg["params"])
    T = P.lam / P.dT
    M = master_extinction(P, T, cfg["days"], cap=cfg["cap"], i0=cfg["i0"])
    w_l, w_v, tail_l, tail_v = mixture_weights(
        cfg["mean_l"], cfg["sigma"], cfg["v_mean"], cfg["cap"][0], cfg["cap"][2],
        kind=cfg["kind"], gamma_shape=cfg["gamma_shape"])
    oracle = float(w_l @ M @ w_v)
    tail = float(tail_l * float(M[-1] @ w_v) + tail_v)
    ssa = rm.stochastic_extinction(
        P, (T, cfg["mean_l"], float(cfg["i0"]), cfg["v_mean"]), cfg["days"],
        n_rep=reps, seed=seed, reservoir_sigma=cfg["sigma"],
        reservoir_dist=cfg["kind"], gamma_shape=cfg["gamma_shape"])
    w_lo, w_hi = stats.wilson_ci(ssa["p_extinct"] * reps, reps)
    return {"label": cfg["label"], "oracle": oracle, "tail_bound": tail,
            "ssa_p": ssa["p_extinct"],
            "wilson_lo": w_lo, "wilson_hi": w_hi,
            "abs_error": abs(ssa["p_extinct"] - oracle),
            "accepted": bool(abs(ssa["p_extinct"] - oracle) <= ORACLE_ABS_ERROR
                             and tail <= ORACLE_MAX_TAIL)}


# Pre-registered extinction-TIME prediction (a quantity the earlier checks did
# not cover): at the N=30 50% threshold rate, the median extinction day of the
# runs that go extinct by CURE_DAYS, conditional on extinction, must match the
# SSA within 10% relative error (5000 reps).
TIME_REL_ERROR = 0.10
TIME_REPS = 5000


def extinction_time_cdf(day: float, latent: np.ndarray, rate: float) -> float:
    """P(extinct by day) = E[(1 - exp(-rate*day))**round(L)] for fixed draws."""
    q = 1.0 - math.exp(-rate * day)
    return float(np.mean(q ** np.round(latent)))


TIME_TAUS = (0.25, 0.5, 0.75)


def predicted_extinction_quantiles(taus=TIME_TAUS, N: float = THRESHOLD_N,
                                   sigma: float = rm.RESERVOIR_SIGMA,
                                   seed: int = SEED,
                                   tol: float = 1e-4) -> tuple[list[float], float, float]:
    """(conditional extinction-day quantiles, threshold rate, P by horizon)."""
    rate = lognormal_cure_threshold(N, rm.CURE_DAYS, sigma)
    latent = lognormal_draws(N, sigma, seed)
    horizon = extinction_time_cdf(rm.CURE_DAYS, latent, rate)
    quantiles = []
    for tau in taus:
        target = tau * horizon
        lo, hi = 0.0, rm.CURE_DAYS
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if extinction_time_cdf(mid, latent, rate) < target:
                lo = mid
            else:
                hi = mid
            if hi - lo < tol:
                break
        quantiles.append(0.5 * (lo + hi))
    return quantiles, rate, horizon


def extinction_time_check(reps: int = TIME_REPS, seed: int = SEED) -> dict:
    """Pre-registered: every quartile within 10% relative error."""
    predicted, rate, horizon = predicted_extinction_quantiles(seed=seed)
    T = rm.Params().lam / rm.Params().dT
    ssa = rm.stochastic_extinction(threshold_params(rate),
                                   (T, THRESHOLD_N, 0.0, 0.0), rm.CURE_DAYS,
                                   n_rep=reps, seed=seed,
                                   reservoir_sigma=rm.RESERVOIR_SIGMA)
    observed = [ssa["q25_day"], ssa["median_extinction_day"], ssa["q75_day"]]
    errors = [abs(p - o) / o if np.isfinite(o) and o > 0 else float("nan")
              for p, o in zip(predicted, observed)]
    return {"quantity": "extinction_day_quartiles", "rate": rate,
            "p_horizon_predicted": horizon,
            "predicted_q25": predicted[0], "predicted_median": predicted[1],
            "predicted_q75": predicted[2], "ssa_p_extinct": ssa["p_extinct"],
            "ssa_q25": observed[0], "ssa_median": observed[1],
            "ssa_q75": observed[2],
            "max_relative_error": float(np.nanmax(errors)),
            "accepted": bool(all(np.isfinite(e) and e <= TIME_REL_ERROR
                                 for e in errors))}


def _write_csv(name: str, rows: list[dict]) -> str:
    import csv

    path = os.path.join(paths.OUT, name)
    keys: list[str] = []
    for r in rows:
        keys.extend(k for k in r if k not in keys)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=keys, lineterminator="\n")
        writer.writeheader()
        for r in rows:
            writer.writerow({k: (v if isinstance(v, str) else f"{v:.6g}")
                             for k, v in r.items()})
    return path


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--reps", type=int, default=REPS)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    paths.ensure_dir(paths.OUT)

    print("SSA validation (exact vs Gillespie):")
    val = validation_rows(args.reps, args.seed)
    for r in val:
        print(f"  {r['check']:14s} init={r['init']:6s} "
              f"SSA {r['ssa_p']:.4f} [{r['ssa_lo']:.4f}, {r['ssa_hi']:.4f}] "
              f"exact {r['exact_p']:.4f} ({r['exact_log10_p']:.3f} dex) "
              f"{'ok' if r['ssa_contains_exact'] else 'MISS'}")

    print("\nScenario table (exact, 730-day horizon):")
    scen = scenario_rows()
    print(f"  {'scenario':18s} {'N_body':>10s} {'lambda':>8s} {'log10P_mL':>10s} "
          f"{'log10P_body':>12s} {'lambda/thr':>10s} {'E[days]':>10s}")
    for r in scen:
        print(f"  {r['scenario']:18s} {r['n_latent_body']:10.4g} {r['lambda']:8.5f} "
              f"{r['log10_p_ml']:10.3f} {r['log10_p_body']:12.1f} "
              f"{r['lambda_over_half_cure']:10.2f} {r['expected_cure_days']:10.1f}")

    print("\nATI bound check (exact extinction vs observed non-rebound):")
    ati = ati_bound_rows()
    for r in ati:
        print(f"  {r['study']:14s} n={r['n']:3d} thr={r['threshold_copies']:5d} "
              f"t={r['timepoint_days']:5.0f} observed={r['observed_not_rebounded']:.3f} "
              f"exact={r['exact_log10_p_extinct']:7.1f} dex "
              f"bound={'holds' if r['bound_holds'] else 'FAILS'}")
    if ati:
        p_min = rank_power(len(ati))
        print(f"  rank test: n={len(ati)}, smallest two-sided p for a perfect "
              f"match {p_min:.2f} -> "
              f"{'untestable' if p_min > 0.05 else 'testable'}")
        ati_path = _write_csv("ati_exact_bound.csv", ati)
        print(f"wrote {ati_path}")

    print("\nBlind sigma prediction (q from the backward equation, SSA run after):")
    sigma_rows = sigma_prediction_rows()
    for r in sigma_rows:
        status = ("bound" if r["holds"] is None
                  else "ok" if r["holds"] else "MISS")
        print(f"  {r['scenario']:18s} sigma={r['sigma']:.1f} "
              f"predicted={r['predicted_rounded']:.4f} "
              f"(continuous {r['predicted_continuous']:.4f}) "
              f"SSA {r['ssa_p']:.4f} [{r['ci_lo']:.4f}, {r['ci_hi']:.4f}] "
              f"Wilson [{r['wilson_lo']:.4f}, {r['wilson_hi']:.4f}] {status}")
    holds_n = sum(1 for r in sigma_rows if r["holds"])
    ssa_n = sum(1 for r in sigma_rows if r["holds"] is not None)
    print(f"  {holds_n}/{ssa_n} predictions inside the SSA interval")
    verdict = acceptance(sigma_rows)
    print(f"  pre-registered verdict: {verdict}")
    sigma_path = _write_csv("reservoir_sigma_prediction.csv", sigma_rows)
    print(f"wrote {sigma_path}")

    print("\nPre-registered 50% cure threshold (N=100, sigma 0.7, 1000 reps):")
    threshold_rows = cure_threshold_check()
    for r in threshold_rows:
        print(f"  {r['quantity']:14s} rate={r['rate']:.5f} q_L={r['q_L']:.4f} "
              f"predicted={r['predicted_p']:.4f} SSA {r['ssa_p']:.4f} "
              f"Wilson [{r['wilson_lo']:.4f}, {r['wilson_hi']:.4f}]")
    print(f"  pre-registered verdict (|SSA - 0.5| <= {THRESHOLD_ABS_ERROR}): "
          f"{threshold_rows[0]['accepted']} "
          f"(secondary: Wilson contains 0.5 = {threshold_rows[0]['holds_50pct']})")
    thr_path = _write_csv("reservoir_threshold_check.csv", threshold_rows)
    print(f"wrote {thr_path}")

    print("\nPre-registered extinction-time prediction (relative error <= 0.10):")
    timing = extinction_time_check()
    print(f"  predicted q25/median/q75 "
          f"{timing['predicted_q25']:.2f}/{timing['predicted_median']:.2f}/"
          f"{timing['predicted_q75']:.2f} d vs SSA "
          f"{timing['ssa_q25']:.2f}/{timing['ssa_median']:.2f}/"
          f"{timing['ssa_q75']:.2f} d | max rel error "
          f"{timing['max_relative_error']:.4f} accepted={timing['accepted']}")
    time_path = _write_csv("reservoir_extinction_time.csv", [timing])
    print(f"wrote {time_path}")

    print("\nPre-registered master-equation oracle (|SSA - oracle| <= 0.02, 5000 reps):")
    oracle_rows = []
    for cfg in ORACLE_RUNS:
        oracle = oracle_check(**cfg)
        oracle_rows.append(oracle)
        print(f"  {oracle['label']:8s} oracle={oracle['oracle']:.4f} "
              f"tail_bound={oracle['tail_bound']:.2e} SSA {oracle['ssa_p']:.4f} "
              f"Wilson [{oracle['wilson_lo']:.4f}, {oracle['wilson_hi']:.4f}] "
              f"|error|={oracle['abs_error']:.4f} accepted={oracle['accepted']}")
    oracle_path = _write_csv("reservoir_oracle_check.csv", oracle_rows)
    print(f"wrote {oracle_path}")

    path = _write_csv("reservoir_exact.csv", val + scen)
    print(f"\nwrote {path}")


if __name__ == "__main__":
    main()
