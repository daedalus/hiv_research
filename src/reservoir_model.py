"""Track 2 - Compartmental model of HIV latent-reservoir persistence and cure.

A four-compartment deterministic model (target CD4 T cells T, latently
infected L, productively infected I, free virus V) is run through four phases:
untreated infection -> suppressive ART -> a cure intervention -> analytic
treatment interruption (ATI). We then compare cure strategies by how much
reservoir survives and how long rebound takes after ATI.

This is a *qualitative* model. Parameters are literature-typical orders of
magnitude, not a fit to a particular patient. The value is in comparing
strategies under identical assumptions, not in predicting absolute rebound
times.

Beyond the deterministic comparison, three robustness layers sit on the same
model: a sensitivity sweep of the reservoir parameters (does the strategy
ranking survive 4-fold parameter changes?), a parameter-distribution ensemble
(each draw is a plausible patient from literature-derived priors, and every
scenario is run paired on the same draw) and an exact stochastic cell-virion
simulation (with a reservoir of a few cells, going extinct is a matter of
chance the ODE cannot show - it only tracks the mean).

Usage:
    python -m src.main reservoir_model [--reps 200] [--seed 0]
Outputs:
    outputs/reservoir_summary.csv, outputs/reservoir_timeseries.csv,
    outputs/reservoir_sensitivity.csv, outputs/reservoir_rank_stability.csv,
    outputs/reservoir_screening.csv, outputs/reservoir_ensemble.csv,
    outputs/reservoir_ensemble_params.csv,
    outputs/reservoir_ensemble_summary.csv,
    outputs/reservoir_ati_comparison.csv,
    outputs/reservoir_ati_stochastic.csv,
    outputs/reservoir_ati_stochastic_sensitivity.csv,
    outputs/reservoir_extinction.csv,
    outputs/reservoir_extinction_scale.csv, outputs/reservoir_mechanism.csv,
    outputs/reservoir_model.png, outputs/reservoir_sensitivity.png,
    outputs/reservoir_ensemble.png, outputs/reservoir_extinction.png,
    outputs/reservoir_ati_stochastic.png
"""
from __future__ import annotations

import csv
import math
import os
from dataclasses import dataclass, field, replace

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import digamma

from .lib import design, paths, plotting, stats

# initial condition vector order: [T, L, I, V]
NAMES = ["T", "L", "I", "V"]

# fraction of new infections blocked by suppressive ART
ART_BLOCK = 0.995
# days of cure intervention (Phase C, ART kept on) and of treatment interruption
CURE_DAYS = 730.0
ATI_DAYS = 730.0
# phase boundaries: untreated year, then two years of ART, then the cure phase
T_ART_START = 365.0
T_CURE_START = T_ART_START + 730.0
T_ATI = T_CURE_START + CURE_DAYS
# Viral-load thresholds for rebound. ATI studies use 20, 50, 200 or 1000
# copies/mL, so a rebound time is only comparable at the same threshold.
REBOUND_THRESHOLDS = (20.0, 50.0, 200.0, 1000.0)

# Antibody (ADCC) layer: the mogamulizumab phase 3 trial in HAM/TSP reduced
# HTLV-1 proviral load by 59.39% over its 24-week double-blind period
# (Sato et al., J Neurol 2024). Exponential killing calibrated to that:
# k = -ln(1 - 0.5939) / 168 days ~ 5.4e-3/day.
# This is an illustrative analogy, not a measured HIV ADCC rate: the drug is
# anti-CCR4 acting on HTLV-1-infected cells, so its effect on HIV productively
# infected cells is a stand-in. The structural conclusion below (I-killing
# cannot drain L under fully suppressive ART) does not depend on the value.
AB_KILL_WINDOW_DAYS = 168.0
AB_KILL_FRACTION = 0.5939
AB_KILL = -math.log(1.0 - AB_KILL_FRACTION) / AB_KILL_WINDOW_DAYS

# Reservoir-governing parameters the sensitivity sweep perturbs, and the
# multiplicative folds applied to each (1.0 = baseline control run).
SWEEP_PARAMS = ("deltaL", "r", "alpha")
# Intervention knobs swept by scaling each scenario's own value: the ranking
# of strategies must not hinge on the assumed intervention strength.
INTERVENTION_PARAMS = ("lra", "kill_boost", "edit", "ab_kill", "lock")
SWEEP_FOLDS = (0.25, 1.0, 4.0)

# Stochastic layer defaults: replicates per scenario and the RNG seed.
EXTINCTION_REPS = 200
EXTINCTION_SEED = 0
# Lognormal spread of the initial latent reservoir (sigma of ln), mean
# preserving. Not a patient fit: it encodes that the ODE mean is not a
# patient count and that qVOA/IPDA estimates for one person span several-fold.
RESERVOIR_SIGMA = 0.7
# Skip the SSA when its rigorous extinction bound is below this; the result
# is then an upper bound (method="bound"), never a measured zero.
EXTINCTION_BOUND_SKIP = 1.0e-2
# The ODE is per mL. A body-scale reservoir is VOLUME_ML times the ODE count,
# so the P(extinct) at scale 1 describes one millilitre, not a person.
VOLUME_ML = 5000.0
EXTINCTION_SCALES = (1.0, 100.0, 1000.0, VOLUME_ML)


@dataclass
class Params:
    lam: float = 1.0e4      # target-cell production (cells/mL/day)
    dT: float = 0.01       # target-cell death rate (/day)
    k: float = 2.4e-8      # infection rate (per virion per cell per day)
    alpha: float = 1.0e-3   # fraction of new infections entering latency
    deltaI: float = 1.0    # death of productively infected cells (/day)
    deltaL: float = 5.0e-4  # death/decay of latently infected cells (/day)
    p: float = 1.0e3       # viral production per infected cell (/day)
    c: float = 23.0        # viral clearance (/day)
    r: float = 1.0e-3      # baseline reactivation of latently infected cells (/day)
    # intervention knobs (all 0 = none)
    art: float = 0.0       # fraction block of new infection (0..~0.995)
    lra: float = 0.0       # added reactivation rate from latency-reversing agents (/day)
    kill_boost: float = 0.0  # added death of I from immune killing (/day)
    ab_kill: float = 0.0    # antibody-mediated killing of I (ADCC, /day)
    edit: float = 0.0      # CRISPR proviral-excision rate on L and I (/day)
    lock: float = 0.0      # fraction reduction of reactivation (block-and-lock, 0..1)


def rhs(t, y, P: Params):
    T, L, infected, V = y
    T = max(T, 0.0)
    V = max(V, 0.0)
    inf_eff = (1.0 - P.art) * P.k * T * V          # ART blocks new infection
    react = (1.0 - P.lock) * (P.r + P.lra) * L     # reactivation (block-and-lock reduces)
    killI = P.deltaI + P.kill_boost + P.ab_kill
    # ART must block the infection loss of target cells too: using the raw
    # k*T*V here would deplete CD4 at the untreated rate under 99.5% ART.
    dT = P.lam - P.dT * T - inf_eff
    dL = P.alpha * inf_eff - P.deltaL * L - react - P.edit * L
    dI = (1.0 - P.alpha) * inf_eff + react - killI * infected - P.edit * infected
    dV = P.p * infected - P.c * V
    return [dT, dL, dI, dV]


def integrate(y0, P: Params, t0: float, t1: float, n: int = 400):
    t_eval = np.linspace(t0, t1, n)
    sol = solve_ivp(rhs, (t0, t1), y0, args=(P,), method="LSODA",
                    t_eval=t_eval, max_step=5.0, rtol=1e-7, atol=1e-3)
    return sol.t, sol.y


@dataclass
class Scenario:
    name: str
    description: str
    intervention: dict = field(default_factory=dict)


SCENARIOS = [
    Scenario("ART only", "No cure intervention.", {}),
    Scenario("Shock-and-kill", "Partial LRA reactivation + enhanced immune killing.",
             {"lra": 0.005, "kill_boost": 0.5}),
    Scenario("Block-and-lock", "Silence the reservoir (no reactivation).",
             {"lock": 0.98}),
    Scenario("CRISPR excision", "Proviral excision on L and I.",
             {"edit": 0.02}),
    Scenario("Antibody (ADCC)", "Antibody killing of infected cells, calibrated "
             "to the mogamulizumab HAM/TSP trial.", {"ab_kill": AB_KILL}),
    Scenario("Combination", "Excision + partial reactivation + killing.",
             {"edit": 0.01, "lra": 0.005, "kill_boost": 0.5}),
]


def ati_params(P: Params) -> Params:
    """Parameters at treatment interruption: ART and every cure knob stop.

    The non-intervention parameters stay at ``P``: resetting to ``Params()``
    silently discarded the sensitivity sweep's perturbation for the whole ATI
    phase, so rebound times looked parameter-independent after day 1825.
    """
    return replace(P, art=0.0, lra=0.0, kill_boost=0.0, ab_kill=0.0,
                   edit=0.0, lock=0.0)


def run_scenario(sc: Scenario, base: Params | None = None,
                 intervention_scale: dict[str, float] | None = None,
                 art_block: float = ART_BLOCK) -> dict:
    # base lets the sensitivity sweep perturb parameters; None = baseline
    P = base if base is not None else Params()
    # Phase A: untreated infection from a small inoculum to set point
    y = [1.0e6, 0.0, 0.0, 50.0]
    _, Y = integrate(y, P, 0, T_ART_START, n=200)
    y = Y[:, -1]
    setpoint = dict(zip(NAMES, y))

    # Phase B: suppressive ART for 2 years
    P_art = replace(P, art=art_block)
    _, Y = integrate(y, P_art, T_ART_START, T_CURE_START, n=300)
    y = Y[:, -1]
    reservoir_on_art = y[1]

    # Phase C: ART + cure intervention for 2 years. intervention_scale
    # multiplies the scenario's own knob values (sensitivity sweep).
    P_cure = replace(P_art, **sc.intervention)
    if intervention_scale:
        P_cure = replace(P_cure, **{
            k: getattr(P_cure, k) * f
            for k, f in intervention_scale.items() if k in sc.intervention})
    tC, YC = integrate(y, P_cure, T_CURE_START, T_ATI, n=400)
    y = YC[:, -1]
    y_after_cure = y
    reservoir_after_cure = y[1]

    # Phase D: ATI - stop ART (and intervention), watch rebound
    P_ati = ati_params(P)
    tD, YD = integrate(y, P_ati, T_ATI, T_ATI + ATI_DAYS, n=600)
    V = YD[3]
    # first crossing of each threshold; nan = no rebound within the horizon
    rebound = {}
    for threshold in REBOUND_THRESHOLDS:
        idx = np.where(V > threshold)[0]
        rebound[threshold] = (float(tD[idx[0]] - T_ATI) if len(idx)
                              else float("nan"))
    rebound_day = rebound[1000.0]

    return {
        "scenario": sc.name,
        "setpoint_V": setpoint["V"],
        "setpoint_CD4": setpoint["T"],
        "reservoir_on_ART": reservoir_on_art,
        "reservoir_after_cure": reservoir_after_cure,
        "reservoir_log10_reduction_vs_ART": float(
            np.log10(max(reservoir_on_art, 1e-12)) - np.log10(max(reservoir_after_cure, 1e-12))),
        "rebound_day_after_ATI": rebound_day,
        "rebound_days": rebound,
        "v_at_ati": float(y_after_cure[3]),
        "_phaseC": (tC, YC),
        "_phaseD": (tD, YD),
        # state and parameters at the end of the cure phase, reused by the
        # stochastic extinction layer (never written to the CSV)
        "_y_after_cure": y_after_cure,
        "_P_cure": P_cure,
    }


def _write_csv(name: str, keys: list[str], rows: list[dict]) -> None:
    """Write ``rows`` to outputs/<name>; strings verbatim, numbers as %g."""
    with open(os.path.join(paths.OUT, name), "w") as fh:
        fh.write(",".join(keys) + "\n")
        for r in rows:
            fh.write(",".join(
                r[k] if isinstance(r[k], str) else f"{r[k]:.5g}" for k in keys) + "\n")


# --------------------------------------------------- parameter sensitivity
def sensitivity_sweep(scenarios: list[Scenario] | None = None,
                      params: tuple[str, ...] = SWEEP_PARAMS + INTERVENTION_PARAMS,
                      folds: tuple[float, ...] = SWEEP_FOLDS) -> list[dict]:
    """Run every scenario under each (parameter, fold); one row per run.

    Base parameters perturb ``Params``; intervention knobs scale each
    scenario's own value, so a strategy's ranking cannot be an artifact of
    the assumed intervention strength. The fold-1.0 runs are computed once
    and reused, so a full sweep costs ``len(folds) - 1`` extra scenario sets
    per parameter over the baseline.
    """
    scenarios = SCENARIOS if scenarios is None else scenarios
    baseline = {sc.name: run_scenario(sc) for sc in scenarios}
    rows = []
    for name in params:
        base_val = getattr(Params(), name)
        for fold in folds:
            if fold == 1.0:
                results = baseline
            elif name in INTERVENTION_PARAMS:
                results = {sc.name: run_scenario(sc, intervention_scale={name: fold})
                           for sc in scenarios}
            else:
                P = replace(Params(), **{name: base_val * fold})
                results = {sc.name: run_scenario(sc, base=P) for sc in scenarios}
            for sc in scenarios:
                r = results[sc.name]
                rows.append({"parameter": name, "fold": fold,
                             "scenario": sc.name,
                             "log10_reduction": r["reservoir_log10_reduction_vs_ART"],
                             "rebound_day": r["rebound_day_after_ATI"]})
    return rows


def screen_parameters(scenarios: list[Scenario] | None = None,
                      params: tuple[str, ...] = SWEEP_PARAMS,
                      fold: float = SWEEP_FOLDS[-1]) -> list[tuple[str, float]]:
    """Plackett-Burman ranking of the sweep parameters, 2*order runs not a grid.

    Response is the mean log10 reservoir reduction across scenarios. The
    folded design cancels two-factor aliasing; effects are in log10 units of
    the response, so only their ranking and relative size are meaningful.
    """
    scenarios = SCENARIOS if scenarios is None else scenarios
    base = Params()
    factors = {name: (getattr(base, name) / fold, getattr(base, name) * fold)
               for name in params}

    def response(cfg: dict[str, float]) -> float:
        P = replace(base, **cfg)
        return float(np.mean([run_scenario(sc, base=P)["reservoir_log10_reduction_vs_ART"]
                              for sc in scenarios]))

    return design.screen(factors, response, fold=True)


def rank_stability(rows: list[dict]) -> list[dict]:
    """Spearman of the scenario ranking at each (parameter, fold) vs fold 1.0.

    Ranking key is the log10 reservoir reduction. The baseline rows score 1.0
    by construction, which is the control that the ranking machinery works.
    """
    groups: dict[tuple[str, float], list[dict]] = {}
    for row in rows:
        groups.setdefault((row["parameter"], row["fold"]), []).append(row)

    out = []
    for name in sorted({p for p, _ in groups}):
        if (name, 1.0) not in groups:
            continue
        base_vals = [r["log10_reduction"]
                     for r in sorted(groups[(name, 1.0)], key=lambda r: r["scenario"])]
        for (pname, fold), group in sorted(groups.items()):
            if pname != name:
                continue
            vals = [r["log10_reduction"]
                    for r in sorted(group, key=lambda r: r["scenario"])]
            out.append({"parameter": name, "fold": fold,
                        "spearman": stats.spearman(vals, base_vals)})
    return out


# ------------------------------------- parameter-distribution ensemble
# Literature-derived priors, not a patient fit: each is lognormal with the
# published estimate as median and a sigma spanning its reported range. A
# draw is one plausible patient; running every scenario on the same draw
# keeps the strategy comparison paired.

@dataclass(frozen=True)
class ParamPrior:
    median: float
    sigma: float        # sigma of ln(x): 90% interval = median * exp(-/+1.645 sigma)
    source: str


PARAM_PRIORS = {
    "deltaI": ParamPrior(0.49, 0.25, "Perelson 1996 Science 271:1582 (0.49 +/- 0.13/day, range 0.26-0.68)"),
    "c": ParamPrior(13.0, 0.6, "Perelson 1996 (3.07 +/- 0.64/day) vs Ramratnam 1999 Lancet (9.1-36/day): geometric centre"),
    "p": ParamPrior(1.0e3, 0.5, "derived from ~10^9-10^10 virions/day and 10^6-10^8 infected cells (not a direct estimate; confounded with k, only k*p is fitted)"),
    "k": ParamPrior(2.4e-8, 0.5, "model-fit range 2.4e-8 to 2.7e-7 mL/virion/day (arXiv:1312.3670)"),
    "deltaL": ParamPrior(5.2e-4, 0.6, "half-life 44 months = 5.18e-4/day (Finzi 1999 PNAS; Siliciano 2003 Nat Med); net 5.4 y and 12 y lower"),
    "r": ParamPrior(1.0e-3, 1.0, "no per-cell estimate in vivo: only r*L ~ 0.167/day is identifiable (Pinkevych 2015 PLoS Pathog)"),
    "alpha": ParamPrior(1.0e-3, 1.0, "no in-vivo estimate; reservoir models span 1e-3 to 1e-1"),
}
# Suppressive ART: residual viremia 1-10 copies/mL implies high efficacy; the
# spread is honest uncertainty, not a measured distribution.
ART_PRIOR_MEAN = 0.995
ART_PRIOR_SD = 0.0025
ENSEMBLE_DRAWS = 200
# A draw whose untreated set point is below this did not establish infection;
# the ensemble is conditioned on productive infection, as patients are.
MIN_SETPOINT_V = 10.0
# A strategy counts as better only beyond this log10 margin. The ADCC
# difference is real but ~1e-5, and a strict float comparison called it a win.
RANK_MARGIN = 0.01


def _beta_from_mean_sd(mean: float, sd: float) -> tuple[float, float]:
    """Beta shape parameters matching a mean and standard deviation."""
    var = sd ** 2
    common = mean * (1.0 - mean) / var - 1.0
    return mean * common, (1.0 - mean) * common


ART_PRIOR_A, ART_PRIOR_B = _beta_from_mean_sd(ART_PRIOR_MEAN, ART_PRIOR_SD)


def sample_params(rng) -> tuple[Params, float]:
    """One ensemble draw: Params from the priors plus an ART efficacy."""
    vals = {name: float(rng.lognormal(math.log(pr.median), pr.sigma))
            for name, pr in PARAM_PRIORS.items()}
    return replace(Params(), **vals), float(rng.beta(ART_PRIOR_A, ART_PRIOR_B))


def uncertainty_ensemble(n_draws: int = ENSEMBLE_DRAWS,
                         seed: int = EXTINCTION_SEED
                         ) -> tuple[list[dict], list[dict]]:
    """Run every scenario on each parameter draw.

    Returns (metric rows, parameter rows). Draws that fail to establish an
    untreated set point are discarded and re-drawn, so every row is a
    productive infection; the conditioning is reported, not hidden.
    """
    rng = np.random.default_rng(seed)
    metrics, param_rows = [], []
    draw, attempts = 0, 0
    while draw < n_draws:
        attempts += 1
        if attempts > 100 * n_draws:
            raise RuntimeError("too many draws failed to establish infection")
        P, art = sample_params(rng)
        results = {sc.name: run_scenario(sc, base=P, art_block=art)
                   for sc in SCENARIOS}
        if results[SCENARIOS[0].name]["setpoint_V"] < MIN_SETPOINT_V:
            continue
        for sc in SCENARIOS:
            r = results[sc.name]
            reb = {f"rebound_{int(thr)}": r["rebound_days"][thr]
                   for thr in REBOUND_THRESHOLDS}
            metrics.append({"draw": draw, "scenario": sc.name,
                            "setpoint_V": r["setpoint_V"],
                            "log10_reduction": r["reservoir_log10_reduction_vs_ART"],
                            "rebound_day": r["rebound_day_after_ATI"],
                            "reservoir_after_cure": r["reservoir_after_cure"],
                            "v_at_ati": r["v_at_ati"],
                            **reb})
        param_rows.append({"draw": draw, "art": art,
                           **{name: getattr(P, name) for name in PARAM_PRIORS}})
        draw += 1
    return metrics, param_rows


def ensemble_summary(rows: list[dict]) -> list[dict]:
    """Per scenario: 5/50/95% quantiles and rank probabilities over draws.

    ``p_above_art`` = P(log10 reduction > ART-only on the same draw);
    ``p_best`` = P(tied for the largest reduction). Both are strict/shared
    over draws, so the rounding of a tie cannot decide a winner.
    """
    by_draw: dict[int, dict[str, dict]] = {}
    for row in rows:
        by_draw.setdefault(row["draw"], {})[row["scenario"]] = row
    out = []
    for sc in SCENARIOS:
        vals = [d[sc.name] for d in by_draw.values() if sc.name in d]
        red = np.array([r["log10_reduction"] for r in vals])
        reb = np.array([r["rebound_day"] for r in vals], dtype=float)
        has_reb = ~np.isnan(reb)
        reb_q = (np.quantile(reb[has_reb], [0.05, 0.5, 0.95])
                 if has_reb.any() else (float("nan"),) * 3)
        best, above = 0, 0
        for d in by_draw.values():
            if sc.name not in d:
                continue
            all_red = [x["log10_reduction"] for x in d.values()]
            best += d[sc.name]["log10_reduction"] >= max(all_red) - RANK_MARGIN
            if sc.name != SCENARIOS[0].name:
                above += (d[sc.name]["log10_reduction"]
                          > d[SCENARIOS[0].name]["log10_reduction"] + RANK_MARGIN)
        out.append({
            "scenario": sc.name, "n": len(vals),
            "reduction_q05": float(np.quantile(red, 0.05)),
            "reduction_median": float(np.median(red)),
            "reduction_q95": float(np.quantile(red, 0.95)),
            "rebound_q05": float(reb_q[0]),
            "rebound_median": float(reb_q[1]),
            "rebound_q95": float(reb_q[2]),
            "rebounded_fraction": float(has_reb.mean()),
            "p_above_art": float(above / len(vals)) if sc.name != SCENARIOS[0].name else float("nan"),
            "p_best": float(best / len(vals)),
        })
    return out


# ------------------------------------------- comparison with ATI studies
# One row per published ATI summary in data/ati_literature.csv. Only
# same-threshold studies are compared: a rebound is a threshold crossing, so
# 20 vs 1000 copies/mL are different endpoints. The model time is a first
# crossing while trials usually require confirmation (later), so the model is
# biased towards being fast; a remaining mismatch is the stronger statement.

ATI_LITERATURE = os.path.join("ati_literature.csv")


def load_ati_studies(path: str | None = None) -> list[dict]:
    """Published ATI summaries (median rebound, threshold, time point)."""
    path = path or os.path.join(paths.DATA, ATI_LITERATURE)
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def _ati_row(study: dict, art: list[dict]) -> dict | None:
    """One study-vs-model row, or None when the study's endpoint is not modelled."""
    if (study.get("comparable") or "").strip() != "yes":
        return None
    thr = int(float(study["threshold_copies"]))
    if thr not in REBOUND_THRESHOLDS:
        return None                                     # different endpoint
    # ATI trials interrupt while suppressed: a draw already above the
    # threshold at interruption has no rebound time to compare.
    eligible = [r for r in art if r["v_at_ati"] < thr]
    vals = np.array([r[f"rebound_{thr}"] for r in eligible], dtype=float)
    rebounded = vals[~np.isnan(vals)]
    t_point = (float(study["timepoint_days"]) if study.get("timepoint_days")
               else float("nan"))
    return {
        "study": study["study"], "n": int(study["n"]), "threshold_copies": thr,
        "model_draws": len(eligible),
        "observed_median_days": float(study["median_days"]) if study.get("median_days") else float("nan"),
        "model_median_days": float(np.median(rebounded)) if len(rebounded) else float("nan"),
        "observed_frac_not_rebounded": float(study["frac_not_rebounded"]) if study.get("frac_not_rebounded") else float("nan"),
        # nan rebound days count as "not rebounded" (True under negated <=)
        "model_frac_not_rebounded": (float(np.mean(~(vals <= t_point)))
                                     if not np.isnan(t_point) else float("nan")),
        "source": study["source"],
    }


def ati_comparison(rows: list[dict], studies: list[dict] | None = None) -> list[dict]:
    """Model rebound (ART-only ensemble) next to each comparable ATI study.

    ``rows`` are ``uncertainty_ensemble`` metrics, which carry the rebound time
    at every threshold. The observed fraction not rebounded is compared at the
    study's time point; the model's nan (no rebound within 2 years) counts as
    not rebounded.
    """
    studies = load_ati_studies() if studies is None else studies
    art = [r for r in rows if r["scenario"] == SCENARIOS[0].name]
    return [row for row in (_ati_row(s, art) for s in studies) if row is not None]


# --------------------------------------------- stochastic extinction layer
# The mean-field ODE hides discreteness: with a reservoir of a few cells,
# extinction is a chance event. We simulate the same model at the cell level
# during the cure phase: L and I are cells, V is an integer number of virions,
# and every L/I/V reaction is one exact event (no quasi-steady state for V).
# T stays deterministic - 1e6 cells/mL fluctuates by ~1/sqrt(1e6) - and follows
# its exact solution between events for the current V, so infection depletes
# target cells at the ART-blocked rate. That continuous T is the one hybrid
# approximation: its slow variation within one waiting interval is neglected.

def extinction_upper_bound(P: Params, latent: float, infected: float,
                           days: float) -> float:
    """Rigorous upper bound on P(extinct by ``days``) for the SSA.

    Consider a modified process that can only go extinct faster: a
    reactivating L disappears without producing I, and infection creates no
    new cells. Then extinction needs every initial cell removed by death,
    editing or (modified) reactivation, so
    P <= (1 - exp(-rate_L*days))**L * (1 - exp(-rate_I*days))**I.
    Free virus only adds infections, so it is ignored (it delays extinction).
    Used to skip runs whose extinction probability is provably negligible.
    """
    rate_l = P.deltaL + P.edit + (1.0 - P.lock) * (P.r + P.lra)
    rate_i = P.deltaI + P.kill_boost + P.ab_kill + P.edit
    p_l = 1.0 - math.exp(-rate_l * days) if rate_l > 0 else 0.0
    p_i = 1.0 - math.exp(-rate_i * days) if rate_i > 0 else 0.0
    return float(p_l ** latent * p_i ** infected)


def reservoir_loss_rate(P: Params) -> float:
    """Per-cell loss rate of the latent reservoir: death + edit + reactivation."""
    return P.deltaL + P.edit + (1.0 - P.lock) * (P.r + P.lra)


def extinction_rhs(t: float, q, P: Params, T: float):
    """Backward-equation RHS for the per-cell extinction probabilities.

    dq_L/dt = (deltaL+edit)(1-q_L) + (1-lock)(r+lra)(q_I-q_L)
    dq_I/dt = (deltaI+kill+ab+edit)(1-q_I) + p q_I (q_V-1)
    dq_V/dt = c(1-q_V) + beta q_V [alpha(q_L-1) + (1-alpha)(q_I-1)]
    with beta = (1-art) k T. I -> V and V + T -> cell leave the parent in
    place, so a surviving parent contributes its own q times the child's
    (q_I q_V, q_V q_L), not the child's alone. At q = 0 the slope is the
    per-cell loss rates.
    """
    q_l, q_i, q_v = q
    beta = (1.0 - P.art) * P.k * T
    return [
        (P.deltaL + P.edit) * (1.0 - q_l)
        + (1.0 - P.lock) * (P.r + P.lra) * (q_i - q_l),
        (P.deltaI + P.kill_boost + P.ab_kill + P.edit) * (1.0 - q_i)
        + P.p * q_i * (q_v - 1.0),
        P.c * (1.0 - q_v)
        + beta * q_v * (P.alpha * (q_l - 1.0)
                        + (1.0 - P.alpha) * (q_i - 1.0)),
    ]


def extinction_q(P: Params, T: float, days: float) -> np.ndarray:
    """Per-cell extinction probabilities q = (q_L, q_I, q_V) at ``days``.

    For the linearised process (target cells fixed at T) the probability
    generating function stays a product, so the extinction probability from
    (L, I, V) is exactly q_L**L * q_I**I * q_V**V. q solves the backward ODE
    below from q(0) = 0; its t -> infinity limit is the minimal fixed point of
    the same equations. Once the fast I/V chain has died out, q_I = q_V = 1
    and q_L(t) = 1 - exp(-reservoir_loss_rate(P) * t).
    """
    sol = solve_ivp(extinction_rhs, (0.0, days), [0.0, 0.0, 0.0],
                    args=(P, T), method="LSODA", rtol=1e-12, atol=1e-14)
    if not sol.success:
        raise RuntimeError(f"extinction ODE failed: {sol.message}")
    return sol.y[:, -1]


GH_NODES = 100


def lognormal_extinction(mean: float, sigma: float, q: float) -> float:
    """E[q**L] for a mean-preserving lognormal L, by Gauss-Hermite quadrature.

    There is no elementary closed form: E[q**L] = E[exp(ln q * e^{mu + sigma Z})]
    with Z standard normal - a Laplace transform of the lognormal. The often-quoted exp(mu ln q + sigma^2 ln(q)^2 / 2) is the MGF
    of a *normal* L, not this expectation (it can exceed 1).
    """
    if mean <= 0:
        return 1.0
    if not 0.0 < q <= 1.0:
        raise ValueError("q must be in (0, 1]")
    nodes, weights = np.polynomial.hermite_e.hermegauss(GH_NODES)
    weights = weights / math.sqrt(2.0 * math.pi)
    mu = math.log(mean) - 0.5 * sigma * sigma
    return float(np.sum(weights * np.exp(math.log(q) * np.exp(mu + sigma * nodes))))


def poisson_extinction(mean: float, q: float) -> float:
    """E[q**L] for L ~ Poisson(mean): exp(-mean(1-q)) exactly."""
    if not 0.0 < q <= 1.0:
        raise ValueError("q must be in (0, 1]")
    return math.exp(-mean * (1.0 - q))


def gamma_extinction(shape: float, scale: float, q: float) -> float:
    """E[q**L] for L ~ Gamma(shape, scale): (1 - scale*ln q)**-shape exactly."""
    if not 0.0 < q <= 1.0:
        raise ValueError("q must be in (0, 1]")
    return float((1.0 - scale * math.log(q)) ** (-shape))


def exact_extinction(P: Params, y0, days: float, volume: float = 1.0,
                     reservoir_sigma: float = 0.0) -> dict:
    """Exact P(extinct by ``days``) for the linearised process, no sampling.

    ``y0`` = [T, L, I, V] per mL and counts scale with ``volume`` (1 = one
    millilitre, VOLUME_ML = body). T is held fixed, the same linearisation the
    SSA makes within a waiting interval. With ``reservoir_sigma`` > 0 the
    latent count is a mean-preserving lognormal draw, as in the SSA, and its
    contribution is E[q_L**L] (lognormal_extinction) instead of q_L**L.
    ``log10_p`` stays finite when the probability underflows, which is the
    normal case at body scale.
    """
    q = extinction_q(P, float(y0[0]), days)
    counts = np.array([y0[1], y0[2], y0[3]], dtype=float) * volume
    if reservoir_sigma > 0 and counts[0] > 0 and 0.0 < q[0] <= 1.0:
        log10_p = float(np.log10(lognormal_extinction(counts[0], reservoir_sigma, q[0]))
                        + counts[1] * np.log10(q[1])
                        + counts[2] * np.log10(q[2]))
    else:
        log10_p = float(np.sum(counts * np.log10(q)))
    p = float(10.0 ** log10_p) if log10_p > -323.0 else 0.0
    return {"q_L": float(q[0]), "q_I": float(q[1]), "q_V": float(q[2]),
            "counts": [float(x) for x in counts],
            "log10_p": log10_p, "p": p, "method": "exact"}


def cure_threshold_rate(N: float, days: float) -> float:
    """Per-cell L-loss rate needed for a 50% chance of cure within ``days``.

    Inverts P = exp(-N*exp(-lambda*days)) = 0.5, i.e.
    lambda = ln(N / ln 2) / days. For N = 1e5 cells and 730 days this is
    ~0.0163/day: only mechanisms that raise the L-loss rate above it can cure
    half the time at body scale within two years.
    """
    if N <= 1 or days <= 0:
        return 0.0
    return math.log(N / math.log(2.0)) / days


def expected_cure_days(P: Params, y0, volume: float = 1.0) -> float:
    """Expected days to sterilising cure in the L-limited regime: H_N / lambda.

    Each latent cell is lost independently at rate lambda = reservoir_loss_rate;
    the last of N exponential clocks has expectation H_N (harmonic number,
    digamma(N+1)+Euler gamma). The short I/V transient is not included. This is
    the timescale the horizon probability depends on, and unlike an SSA median
    it is not conditioned on rare early extinction.
    """
    n = max(float(y0[1]) * volume, 0.0)
    lam = reservoir_loss_rate(P)
    if n <= 0:
        return 0.0
    if lam <= 0:
        return float("inf")
    return float((digamma(n + 1.0) + np.euler_gamma) / lam)


def _cell_virion_event(rng, P: Params, T: float, latent: int, infected: int,
                       virus: int):
    """One exact event of the (L, I, V) process with T deterministic.

    Returns (T, L, I, V, dt) after the event, or None when nothing can happen.
    T is advanced over dt exactly for the current V:
    dT = lam - (dT + (1-art) k V) T.
    """
    a = P.dT + (1.0 - P.art) * P.k * virus
    T_ss = P.lam / a
    rates = (
        (1.0 - P.art) * P.k * T * virus,                  # V + T -> L or I
        (P.deltaL + P.edit) * latent,                     # L -> dead
        (1.0 - P.lock) * (P.r + P.lra) * latent,          # L -> I
        (P.deltaI + P.kill_boost + P.edit + P.ab_kill) * infected,  # I -> dead
        P.p * infected,                                  # I -> V
        P.c * virus,                                     # V -> cleared
    )
    total = sum(rates)
    if total <= 0.0:
        return None                                          # nothing can happen
    dt = rng.exponential(1.0 / total)
    T = T_ss + (T - T_ss) * math.exp(-a * dt)
    u = rng.random() * total
    cum = 0.0
    event = len(rates) - 1
    for j, rate in enumerate(rates):
        cum += rate
        if u <= cum:
            event = j
            break
    if event == 0:
        if rng.random() < P.alpha:
            latent += 1
        else:
            infected += 1
    elif event == 1:
        latent -= 1
    elif event == 2:
        latent -= 1
        infected += 1
    elif event == 3:
        infected -= 1
    elif event == 4:
        virus += 1
    else:
        virus -= 1
    return T, latent, infected, virus, dt


def _simulate_one(rng, P: Params, T: float, latent: int, infected: int,
                  virus: int, days: float) -> tuple[float, int, int, int]:
    """SSA for one replicate; returns (time, L, I, V) at horizon/absorption.

    Exact in the discrete events: infection (V-driven, with target-cell loss),
    L death, L reactivation, I death, virion birth, virion clearance. T is the
    deterministic hybrid input. The absorbing state is L = I = V = 0: with
    free virions still around, "no infected cells" is not a sterilising cure
    because a virion can re-seed infection.
    """
    t = 0.0
    while t < days and (latent or infected or virus):
        step = _cell_virion_event(rng, P, T, latent, infected, virus)
        if step is None:
            break
        T2, latent2, infected2, virus2, dt = step
        if t + dt >= days:
            t = days
            break
        t += dt
        T, latent, infected, virus = T2, latent2, infected2, virus2
    return t, latent, infected, virus


def stochastic_extinction(P: Params, y0, days: float, n_rep: int = EXTINCTION_REPS,
                          seed: int = EXTINCTION_SEED,
                          reservoir_sigma: float = 0.0,
                          reservoir_dist: str = "lognormal",
                          gamma_shape: float = 2.0,
                          bound_skip: float | None = None) -> dict:
    """Probability that the latent reservoir goes extinct within ``days``.

    ``y0`` is [T, L, I] or [T, L, I, V] from the deterministic model. The
    initial latent count is the ODE mean when ``reservoir_sigma`` is 0, else a
    mean-preserving lognormal draw (the ODE mean is not a patient count). I is
    rounded and V is Poisson when not supplied. Extinction means L, I *and* V
    reach 0: with virions still present, an empty cell compartment is not a
    sterilising cure.

    ``reservoir_dist`` selects the reservoir draw: the mean-preserving
    lognormal (default) or a Gamma of the same mean with shape ``gamma_shape``.
    With ``bound_skip``, runs whose rigorous upper bound is below it are not
    simulated: the row reports p_extinct 0, ci_hi = the bound and method
    "bound". That is an upper bound, never a measured zero.
    """
    if n_rep < 1:
        raise ValueError("n_rep must be >= 1")
    rng = np.random.default_rng(seed)
    l_mean = max(float(y0[1]), 0.0)
    i0 = int(round(max(float(y0[2]), 0.0)))
    if l_mean > 0 and reservoir_dist == "gamma":
        # same mean, different shape: the extinction is E[q^L], not q^E[L]
        l0_draws = np.maximum(np.round(
            rng.gamma(gamma_shape, l_mean / gamma_shape, n_rep)), 0)
    elif reservoir_sigma > 0 and l_mean > 0:
        # mean-preserving: E[draw] = l_mean, so the ODE value is recovered
        # on average while individual replicates span several-fold.
        mu = math.log(l_mean) - 0.5 * reservoir_sigma ** 2
        l0_draws = np.maximum(np.round(rng.lognormal(mu, reservoir_sigma, n_rep)), 0)
    else:
        l0_draws = np.full(n_rep, round(l_mean))
    v_mean = max(float(y0[3]) if len(y0) > 3 else P.p * i0 / P.c, 0.0)
    v0_draws = rng.poisson(v_mean, n_rep)

    if bound_skip is not None:
        bounds = [extinction_upper_bound(P, l0, i0, days) for l0 in l0_draws]
        if max(bounds) < bound_skip:
            return {"p_extinct": 0.0, "ci_lo": 0.0, "ci_hi": float(max(bounds)),
                    "p_upper": float(max(bounds)), "method": "bound",
                    "mean_latent_end": float("nan"),
                    "median_extinction_day": float("nan"),
                    "q25_day": float("nan"), "q75_day": float("nan")}

    extinct = np.zeros(n_rep, dtype=bool)
    latent_end = np.zeros(n_rep)
    times = []
    for rep in range(n_rep):
        t, latent, infected, virus = _simulate_one(
            rng, P, float(y0[0]), int(l0_draws[rep]), i0, int(v0_draws[rep]), days)
        latent_end[rep] = latent
        extinct[rep] = latent == 0 and infected == 0 and virus == 0
        if extinct[rep]:
            times.append(t)
    lo, hi = stats.bootstrap_ci(extinct.astype(float))
    return {"p_extinct": float(extinct.mean()), "ci_lo": lo, "ci_hi": hi,
            "p_upper": 1.0, "method": "ssa",
            "mean_latent_end": float(latent_end.mean()),
            "median_extinction_day": float(np.median(times)) if times else float("nan"),
            "q25_day": float(np.percentile(times, 25)) if times else float("nan"),
            "q75_day": float(np.percentile(times, 75)) if times else float("nan")}


def extinction_table(n_rep: int = EXTINCTION_REPS,
                     seed: int = EXTINCTION_SEED) -> list[dict]:
    """Stochastic extinction per scenario, started from its post-cure state.

    The same seed is reused across scenarios (common random numbers) so the
    comparison is as paired as the differing initial means allow.
    """
    rows = []
    for sc in SCENARIOS:
        r = run_scenario(sc)
        out = stochastic_extinction(r["_P_cure"], r["_y_after_cure"],
                                    CURE_DAYS, n_rep=n_rep, seed=seed,
                                    reservoir_sigma=RESERVOIR_SIGMA,
                                    bound_skip=EXTINCTION_BOUND_SKIP)
        rows.append({"scenario": sc.name,
                     "mean_reservoir_after_cure": r["reservoir_after_cure"], **out})
    return rows


def extinction_scale_table(scales=EXTINCTION_SCALES,
                           n_rep: int = 20,
                           seed: int = EXTINCTION_SEED) -> list[dict]:
    """P(extinct) as the reservoir is rescaled from 1 mL to body size.

    The ODE is per mL, so the default SSA starts from ~10-30 latent cells - a
    millilitre's worth. Scaling the starting counts shows that the reported
    extinction probabilities are a property of the assumed reservoir size,
    not a cure prediction: only interventions with a per-cell mechanism keep
    their probability when the reservoir grows.
    """
    rows = []
    for sc in (SCENARIOS[0], SCENARIOS[1], SCENARIOS[3]):  # ART, S&K, CRISPR
        r = run_scenario(sc)
        T0, L0, I0, V0 = r["_y_after_cure"]
        for scale in scales:
            out = stochastic_extinction(
                r["_P_cure"], (T0, L0 * scale, I0 * scale, V0 * scale),
                CURE_DAYS, n_rep=n_rep, seed=seed,
                bound_skip=EXTINCTION_BOUND_SKIP)
            rows.append({"scenario": sc.name, "scale": scale,
                         "p_extinct": out["p_extinct"], "ci_lo": out["ci_lo"],
                         "ci_hi": out["ci_hi"], "p_upper": out["p_upper"],
                         "method": out["method"]})
    return rows


# ------------------------------------------- stochastic ATI layer
# The deterministic ATI is scale-free: being per mL, it rebounds from a
# fractional reservoir (CRISPR leaves ~0.03 of a cell in a body) and its
# rebound time does not depend on how many cells a patient actually has.
# Rebound is a count question, so this layer simulates ATI from the
# whole-body reservoir: explicit virions while the infected-cell count is
# small, then a cell-level tail with V in quasi-steady state once V
# fluctuations are small. The tail is validated against the full process.

ATI_THRESHOLD = 1.0e3     # copies/mL: the rebound definition used throughout
ATI_SWITCH_I = 5          # infected cells at which the cell-level tail starts
# Above this many infected cells the takeoff is certain (the extinction
# probability of a supercritical chain is q**I with q < 1), so the tail
# finishes with the ODE instead of simulating to the viral-load threshold.
ATI_COMMIT_I = 50
ATI_REPS = 100
ATI_SEED = EXTINCTION_SEED


def _ati_tail(rng, P: Params, T: float, latent: int, infected: int,
              days_left: float, threshold: float,
              volume: float) -> tuple[float, str]:
    """Cell-level SSA tail (V quasi-steady): returns (time, outcome).

    outcome is "rebound" when the QSS viral load crosses ``threshold``
    copies/mL, "extinct" when L = I = 0, else "horizon". Counts are whole-body;
    the deterministic finish converts them to per-mL equivalents, where the
    ODE's units are consistent.
    """
    t = 0.0
    beta0 = (1.0 - P.art) * P.k * (P.p / P.c)
    i_threshold = P.c * threshold * volume / P.p
    while t < days_left and (latent or infected):
        if infected >= i_threshold:
            return t, "rebound"
        if infected >= ATI_COMMIT_I:
            # committed takeoff: deterministic finish from the per-mL state
            y0 = [T, latent / volume, infected / volume,
                  P.p * infected / (P.c * volume)]
            tt, Y = integrate(y0, P, t, t + days_left, n=100)
            idx = np.where(Y[3] > threshold)[0]
            if len(idx):
                return float(tt[idx[0]]), "rebound"
            return days_left, "horizon"
        beta = beta0 * T
        rates = (
            (P.deltaL + P.edit) * latent,                     # L -> dead
            (1.0 - P.lock) * (P.r + P.lra) * latent,          # L -> I
            (P.deltaI + P.kill_boost + P.edit + P.ab_kill) * infected,  # I -> dead
            (1.0 - P.alpha) * beta * infected,                # I -> 2I
            P.alpha * beta * infected,                       # I -> I + L
        )
        total = sum(rates)
        if total <= 0.0:
            break
        dt = rng.exponential(1.0 / total)
        if t + dt >= days_left:
            return days_left, "horizon"
        t += dt
        T = P.lam / P.dT + (T - P.lam / P.dT) * math.exp(-P.dT * dt)
        u = rng.random() * total
        cum = 0.0
        event = len(rates) - 1
        for j, rate in enumerate(rates):
            cum += rate
            if u <= cum:
                event = j
                break
        if event == 0:
            latent -= 1
        elif event == 1:
            latent -= 1
            infected += 1
        elif event == 2:
            infected -= 1
        elif event == 3:
            infected += 1
        else:
            latent += 1
    return t, "extinct"


def _ati_one(rng, P: Params, T: float, latent: int, infected: int,
             virus: int, days: float, threshold: float,
             volume: float, i_switch: int) -> tuple[float, str]:
    """One ATI replicate; returns (rebound time or nan, outcome).

    ``threshold`` is in copies/mL, so the whole-body virion count is compared
    against ``threshold * volume``.
    """
    t = 0.0
    while t < days:
        if infected >= i_switch:
            dt, outcome = _ati_tail(rng, P, T, latent, infected, days - t,
                                    threshold, volume)
            if outcome == "rebound":
                return t + dt, outcome
            return float("nan"), outcome
        if not (latent or infected or virus):
            return float("nan"), "extinct"
        step = _cell_virion_event(rng, P, T, latent, infected, virus)
        if step is None:
            return float("nan"), "horizon"
        T2, latent2, infected2, virus2, dt = step
        if t + dt >= days:
            return float("nan"), "horizon"
        t += dt
        T, latent, infected, virus = T2, latent2, infected2, virus2
        if virus > threshold * volume:
            return t, "rebound"
    return float("nan"), "horizon"


def stochastic_ati(P: Params, y0, days: float = ATI_DAYS,
                   n_rep: int = ATI_REPS, seed: int = ATI_SEED,
                   threshold: float = ATI_THRESHOLD,
                   i_switch: int = ATI_SWITCH_I,
                   volume: float = VOLUME_ML,
                   reservoir_sigma: float = RESERVOIR_SIGMA) -> dict:
    """Rebound probability and timing after ATI from the whole-body reservoir.

    ``y0`` = [T, L, I, V] per mL after the cure phase. Counts are drawn for
    ``volume`` millilitres (L lognormal around the mean, I and V Poisson);
    rebound is V > ``threshold`` (or its QSS equivalent in the tail), and
    "extinct" means the reservoir and all virions are gone - a sterilising
    cure, not just a missing rebound in the window.
    """
    if n_rep < 1:
        raise ValueError("n_rep must be >= 1")
    rng = np.random.default_rng(seed)
    l_mean = max(float(y0[1]), 0.0) * volume
    if reservoir_sigma > 0 and l_mean > 0:
        mu = math.log(l_mean) - 0.5 * reservoir_sigma ** 2   # mean-preserving
        l0 = np.maximum(np.round(rng.lognormal(mu, reservoir_sigma, n_rep)), 0)
    else:
        l0 = np.full(n_rep, round(l_mean))
    i0 = rng.poisson(max(float(y0[2]), 0.0) * volume, n_rep)
    v0 = rng.poisson(max(float(y0[3]), 0.0) * volume, n_rep)
    rebound = np.full(n_rep, np.nan)
    outcomes = []
    for rep in range(n_rep):
        t, outcome = _ati_one(rng, P, float(y0[0]), int(l0[rep]), int(i0[rep]),
                              int(v0[rep]), days, threshold, volume, i_switch)
        outcomes.append(outcome)
        if outcome == "rebound":
            rebound[rep] = t
    n_reb = int(np.count_nonzero(~np.isnan(rebound)))
    lo, hi = stats.wilson_ci(n_reb, n_rep)
    return {"p_rebound": n_reb / n_rep, "p_rebound_ci_lo": lo,
            "p_rebound_ci_hi": hi,
            "p_extinct": outcomes.count("extinct") / n_rep,
            "median_rebound_day": (float(np.median(rebound[~np.isnan(rebound)]))
                                   if n_reb else float("nan")),
            "n_rep": n_rep}


def ati_stochastic_table(n_rep: int = ATI_REPS,
                         seed: int = ATI_SEED) -> list[dict]:
    """Deterministic vs stochastic ATI for every cure scenario.

    The deterministic time is the per-mL ODE's; the stochastic one starts from
    the same post-cure state but counts whole-body cells, so the two answer
    different questions and a disagreement is the point.
    """
    rows = []
    for sc in SCENARIOS:
        r = run_scenario(sc)
        out = stochastic_ati(Params(), r["_y_after_cure"], n_rep=n_rep, seed=seed)
        rows.append({"scenario": sc.name,
                     "reservoir_after_cure": r["reservoir_after_cure"],
                     "deterministic_rebound_day": r["rebound_day_after_ATI"], **out})
    return rows


ATI_SENS_FOLDS = (0.1, 1.0, 10.0)
ATI_SENS_VOLUMES = (1000.0, 5000.0, 10000.0)


def ati_stochastic_sensitivity(folds=ATI_SENS_FOLDS,
                               volumes=ATI_SENS_VOLUMES,
                               n_rep: int = 50,
                               seed: int = ATI_SEED) -> list[dict]:
    """Challenge the ATI split: reactivation rate x assumed body volume.

    CRISPR/combination are the deep-cure cases and shock-and-kill the
    macroscopic control. If the split survived only at r = 1e-3 and
    5000 mL it would be an assumption, not a result.
    """
    names = ("CRISPR excision", "Combination", "Shock-and-kill")
    scs = {s.name: s for s in SCENARIOS}
    base = Params()
    rows = []
    for name in names:
        r0 = run_scenario(scs[name])
        for fold in folds:
            for vol in volumes:
                out = stochastic_ati(replace(base, r=base.r * fold),
                                     r0["_y_after_cure"], n_rep=n_rep,
                                     seed=seed, volume=vol)
                rows.append({"scenario": name, "r_fold": fold, "volume": vol,
                             "p_rebound": out["p_rebound"],
                             "p_extinct": out["p_extinct"]})
    return rows


def adcc_mechanism_check() -> list[dict]:
    """The ADCC null is conditional on suppressive ART, not vacuous.

    Under ART, L has no infection source, so killing I cannot change it. With
    ART off, faster I death reduces de novo infection and therefore L - the
    same knob does move the reservoir when the mechanism it targets is live.
    """
    rows = []
    for art in (0.0, ART_BLOCK):
        base = run_scenario(Scenario("ART only", "", {}), art_block=art)
        ab = run_scenario(Scenario("Antibody (ADCC)", "",
                                   {"ab_kill": AB_KILL}), art_block=art)
        for name, r in (("ART only", base), ("Antibody (ADCC)", ab)):
            rows.append({"art_block": art, "scenario": name,
                         "reservoir_after_cure": r["reservoir_after_cure"]})
    return rows


def _plot_sensitivity(plt, sweep_rows: list[dict], stability: list[dict]) -> None:
    """One panel per swept parameter: reduction vs fold, line per scenario."""
    params = list(SWEEP_PARAMS)
    fig, axes = plt.subplots(1, len(params), figsize=(13, 4.0), sharey=True,
                             squeeze=False)
    for ax, name in zip(axes[0], params):
        for sc in SCENARIOS:
            pts = [(r["fold"], r["log10_reduction"]) for r in sweep_rows
                   if r["parameter"] == name and r["scenario"] == sc.name]
            folds, vals = zip(*pts)
            ax.plot(folds, vals, marker="o", label=sc.name)
        rho = [r["spearman"] for r in stability
               if r["parameter"] == name and r["fold"] != 1.0]
        ax.set_title(f"{name} (min rho {np.nanmin(rho):.2f})")
        ax.set_xscale("log")
        ax.set_xlabel("fold change vs baseline")
        ax.axhline(1.0, ls="--", c="k", lw=0.7)
    axes[0][0].set_ylabel("log10 reservoir reduction")
    axes[0][0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(paths.OUT, "reservoir_sensitivity.png"), dpi=140)
    plt.close(fig)


def _plot_ensemble(plt, summary: list[dict]) -> None:
    """Median and 90% interval per scenario, from the parameter ensemble."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2), sharey=True)
    for ax, key, label in (
            (axes[0], "reduction", "log10 reservoir reduction vs ART"),
            (axes[1], "rebound", "days to rebound after ATI")):
        for j, s in enumerate(summary):
            lo, med, hi = (s[f"{key}_q05"], s[f"{key}_median"],
                           s[f"{key}_q95"])
            ax.plot([lo, hi], [j, j], lw=3, alpha=0.5, color="C0")
            ax.plot(med, j, "o", color="C0")
        ax.set_yticks(range(len(summary)), [s["scenario"] for s in summary])
        ax.set_xlabel(label)
    fig.tight_layout()
    fig.savefig(os.path.join(paths.OUT, "reservoir_ensemble.png"), dpi=140)
    plt.close(fig)


def _plot_ati_stochastic(plt, rows: list[dict]) -> None:
    """P(rebound) with Wilson CI; deterministic rebound day annotated."""
    names = [r["scenario"] for r in rows]
    p = np.array([r["p_rebound"] for r in rows])
    lo = np.array([r["p_rebound_ci_lo"] for r in rows])
    hi = np.array([r["p_rebound_ci_hi"] for r in rows])
    fig, ax = plt.subplots(figsize=(8.0, 4.0))
    ax.bar(range(len(names)), p, yerr=np.clip([p - lo, hi - p], 0, None), capsize=3)
    ax.set_xticks(range(len(names)), names, rotation=25, ha="right")
    ax.set_ylabel("P(rebound within 2 years)")
    ax.set_ylim(0, 1.05)
    for j, r in enumerate(rows):
        ax.text(j, max(p[j], hi[j]) + 0.03,
                f"{r['deterministic_rebound_day']:.0f} d", ha="center", fontsize=7)
    ax.set_title("Stochastic ATI (whole-body reservoir); labels = deterministic ATI")
    fig.tight_layout()
    fig.savefig(os.path.join(paths.OUT, "reservoir_ati_stochastic.png"), dpi=140)
    plt.close(fig)


def _plot_extinction(plt, ext_rows: list[dict]) -> None:
    """Bars = P(reservoir extinct after the cure phase), whiskers = 95% CI."""
    names = [r["scenario"] for r in ext_rows]
    p = np.array([r["p_extinct"] for r in ext_rows])
    yerr = np.array([[p[i] - r["ci_lo"], r["ci_hi"] - p[i]]
                     for i, r in enumerate(ext_rows)]).T
    fig, ax = plt.subplots(figsize=(7.5, 4.0))
    ax.bar(range(len(names)), p, yerr=np.clip(yerr, 0, None), capsize=3)
    ax.set_xticks(range(len(names)), names, rotation=25, ha="right")
    ax.set_ylabel("P(reservoir extinct after cure)")
    ax.set_ylim(0, 1)
    ax.set_title("Stochastic extinction of the latent reservoir")
    fig.tight_layout()
    fig.savefig(os.path.join(paths.OUT, "reservoir_extinction.png"), dpi=140)
    plt.close(fig)


def _print_ensemble(params: list[dict], summary: list[dict],
                    ati_rows: list[dict]) -> None:
    """Console report of the parameter ensemble and the ATI comparison."""
    print(f"\nensemble ({len(params)} draws)")
    print(f"{'scenario':18s} {'reduction median [5,95]':>26s} "
          f"{'P(>ART)':>8s} {'P(best)':>8s}")
    for s in summary:
        print(f"{s['scenario']:18s} "
              f"{s['reduction_median']:8.2f} "
              f"[{s['reduction_q05']:5.2f},{s['reduction_q95']:5.2f}] "
              f"{s['p_above_art']:8.2f} {s['p_best']:8.2f}")

    print("\nATI comparison (ART-only ensemble, same rebound threshold)")
    print(f"{'study':14s} {'thr':>5s} {'draws':>6s} {'obs_med':>8s} "
          f"{'model_med':>10s} {'obs_late':>9s} {'model_late':>10s}")
    for a in ati_rows:
        print(f"{a['study']:14s} {a['threshold_copies']:5d} "
              f"{a['model_draws']:6d} {a['observed_median_days']:8.1f} "
              f"{a['model_median_days']:10.1f} "
              f"{a['observed_frac_not_rebounded']:9.2f} "
              f"{a['model_frac_not_rebounded']:10.2f}")


def run(reps: int = EXTINCTION_REPS, seed: int = EXTINCTION_SEED) -> None:
    paths.ensure_dir(paths.OUT)
    results = [run_scenario(sc) for sc in SCENARIOS]

    # summary csv
    keys = ["scenario", "setpoint_V", "setpoint_CD4", "reservoir_on_ART",
            "reservoir_after_cure", "reservoir_log10_reduction_vs_ART",
            "rebound_day_after_ATI"]
    _write_csv("reservoir_summary.csv", keys, results)

    # long timeseries (phase C+D) for plotting / reuse
    ts_rows = []
    for r in results:
        for phase, key in (("cure", "_phaseC"), ("ATI", "_phaseD")):
            t, Y = r[key]
            for j in range(len(t)):
                ts_rows.append({"scenario": r["scenario"], "phase": phase,
                                "day": t[j], "CD4": Y[0, j], "latent": Y[1, j],
                                "infected": Y[2, j], "virus": Y[3, j]})
    _write_csv("reservoir_timeseries.csv",
               ["scenario", "phase", "day", "CD4", "latent", "infected", "virus"],
               ts_rows)

    # sensitivity sweep: does the strategy ranking survive parameter changes?
    sweep_rows = sensitivity_sweep()
    stability = rank_stability(sweep_rows)
    _write_csv("reservoir_sensitivity.csv",
               ["parameter", "fold", "scenario", "log10_reduction", "rebound_day"],
               sweep_rows)
    _write_csv("reservoir_rank_stability.csv", ["parameter", "fold", "spearman"],
               stability)

    # screening: rank the parameters' main effects with a folded PB design
    # (2 * Hadamard order runs) instead of the full one-at-a-time grid
    screen = screen_parameters()
    _write_csv("reservoir_screening.csv", ["parameter", "effect"],
               [{"parameter": p, "effect": e} for p, e in screen])

    # parameter-distribution ensemble: literature-derived priors, all
    # scenarios paired on each draw (one draw = one plausible patient)
    ens_rows, ens_params = uncertainty_ensemble(seed=seed)
    ens_summary = ensemble_summary(ens_rows)
    _write_csv("reservoir_ensemble.csv",
               ["draw", "scenario", "setpoint_V", "log10_reduction",
                "rebound_day", "reservoir_after_cure", "v_at_ati",
                *[f"rebound_{int(thr)}" for thr in REBOUND_THRESHOLDS]], ens_rows)
    _write_csv("reservoir_ensemble_params.csv", ["draw", "art", *PARAM_PRIORS],
               ens_params)
    _write_csv("reservoir_ensemble_summary.csv",
               ["scenario", "n", "reduction_q05", "reduction_median",
                "reduction_q95", "rebound_q05", "rebound_median",
                "rebound_q95", "rebounded_fraction", "p_above_art", "p_best"],
               ens_summary)

    # external check: model rebound vs published ATI medians, same threshold
    ati_rows = ati_comparison(ens_rows)
    _write_csv("reservoir_ati_comparison.csv",
               ["study", "n", "threshold_copies", "model_draws",
                "observed_median_days", "model_median_days",
                "observed_frac_not_rebounded", "model_frac_not_rebounded",
                "source"], ati_rows)

    # ATI at whole-body scale: the deterministic per-mL rebound is not a
    # patient statistic, so compare the two on every cure scenario
    ati_stoch_rows = ati_stochastic_table(n_rep=min(reps, ATI_REPS), seed=seed)
    _write_csv("reservoir_ati_stochastic.csv",
               ["scenario", "reservoir_after_cure", "deterministic_rebound_day",
                "p_rebound", "p_rebound_ci_lo", "p_rebound_ci_hi",
                "p_extinct", "median_rebound_day", "n_rep"], ati_stoch_rows)
    # challenge: reactivation rate x body volume must not be what decides it
    ati_sens_rows = ati_stochastic_sensitivity(n_rep=min(reps, 50), seed=seed)
    _write_csv("reservoir_ati_stochastic_sensitivity.csv",
               ["scenario", "r_fold", "volume", "p_rebound", "p_extinct"],
               ati_sens_rows)

    # stochastic extinction: how likely is the reservoir to die out by chance?
    ext_rows = extinction_table(n_rep=reps, seed=seed)
    _write_csv("reservoir_extinction.csv",
               ["scenario", "mean_reservoir_after_cure", "p_extinct", "ci_lo",
                "ci_hi", "p_upper", "method", "mean_latent_end",
                "median_extinction_day"], ext_rows)

    # scale check: the SSA starts from a millilitre's reservoir, so show how
    # P(extinct) collapses when the same model is run at body scale
    scale_rows = extinction_scale_table(n_rep=min(reps, 20), seed=seed)
    _write_csv("reservoir_extinction_scale.csv",
               ["scenario", "scale", "p_extinct", "ci_lo", "ci_hi", "p_upper",
                "method"], scale_rows)

    # ADCC mechanism: under ART the null is structural; without ART it moves
    mech_rows = adcc_mechanism_check()
    _write_csv("reservoir_mechanism.csv",
               ["art_block", "scenario", "reservoir_after_cure"], mech_rows)

    # plot
    plt = plotting.pyplot()

    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))
    for r in results:
        tD, YD = r["_phaseD"]
        axes[0].plot(tD - T_ATI, np.maximum(YD[3], 1e-2), label=r["scenario"])
        axes[1].plot(tD - T_ATI, np.maximum(YD[1], 1e-6), label=r["scenario"])
    axes[0].set_yscale("log")
    axes[0].set_xlabel("days after ATI")
    axes[0].set_ylabel("viral load (copies/mL)")
    axes[0].set_title("Viral rebound after treatment interruption")
    axes[0].axhline(1e3, ls="--", c="k", lw=0.7)
    axes[1].set_yscale("log")
    axes[1].set_xlabel("days after ATI")
    axes[1].set_ylabel("latent reservoir (cells/mL)")
    axes[1].set_title("Latent reservoir after ATI")
    axes[0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(paths.OUT, "reservoir_model.png"), dpi=140)
    plt.close(fig)

    _plot_sensitivity(plt, sweep_rows, stability)
    _plot_ensemble(plt, ens_summary)
    _plot_extinction(plt, ext_rows)
    _plot_ati_stochastic(plt, ati_stoch_rows)

    print(f"{'scenario':18s} {'res_on_ART':>11s} {'res_after':>11s} "
          f"{'log10↓':>7s} {'rebound_d':>10s}")
    for r in results:
        print(f"{r['scenario']:18s} {r['reservoir_on_ART']:11.3g} "
              f"{r['reservoir_after_cure']:11.3g} "
              f"{r['reservoir_log10_reduction_vs_ART']:7.2f} "
              f"{r['rebound_day_after_ATI']:10.1f}")

    print(f"\n{'parameter':10s} {'fold':>6s} {'rho':>6s}")
    for s in stability:
        print(f"{s['parameter']:10s} {s['fold']:6.2f} {s['spearman']:6.2f}")

    print(f"\n{'screened parameter':20s} {'effect (log10)':>14s}")
    for name, effect in screen:
        print(f"{name:20s} {effect:14.3f}")

    _print_ensemble(ens_params, ens_summary, ati_rows)

    print(f"\nstochastic ATI ({ati_stoch_rows[0]['n_rep']} reps, whole-body reservoir)")
    print(f"{'scenario':18s} {'P(rebound)':>10s} {'95% CI':>13s} "
          f"{'P(extinct)':>10s} {'median_d':>9s} {'det_d':>8s}")
    for r in ati_stoch_rows:
        print(f"{r['scenario']:18s} {r['p_rebound']:10.2f} "
              f"[{r['p_rebound_ci_lo']:.2f},{r['p_rebound_ci_hi']:.2f}] "
              f"{r['p_extinct']:10.2f} {r['median_rebound_day']:9.1f} "
              f"{r['deterministic_rebound_day']:8.1f}")

    print(f"\n{'scenario':18s} {'mean_res_after':>14s} {'P(extinct)':>10s} "
          f"{'95% CI':>13s} {'median_d':>9s}")
    for r in ext_rows:
        print(f"{r['scenario']:18s} {r['mean_reservoir_after_cure']:14.3g} "
              f"{r['p_extinct']:10.2f} [{r['ci_lo']:.2f},{r['ci_hi']:.2f}] "
              f"{r['median_extinction_day']:9.1f}")

    print(f"\n{'scenario':18s} {'scale':>8s} {'P(extinct)':>10s} {'95% CI':>13s} "
          f"{'method':>7s}")
    for r in scale_rows:
        print(f"{r['scenario']:18s} {r['scale']:8.0f} {r['p_extinct']:10.2f} "
              f"[{r['ci_lo']:.2f},{r['ci_hi']:.2f}] {r['method']:>7s}")
    print("\nADCC mechanism (reservoir after cure):")
    for r in mech_rows:
        print(f"  art {r['art_block']:.3f}  {r['scenario']:18s} "
              f"{r['reservoir_after_cure']:.4g}")
