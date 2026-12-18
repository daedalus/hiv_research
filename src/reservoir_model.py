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

Beyond the deterministic comparison, two robustness layers sit on the same
model: a sensitivity sweep of the reservoir parameters (does the strategy
ranking survive 4-fold parameter changes?) and a stochastic, cell-level
extinction analysis (with a reservoir of a few cells, going extinct is a
matter of chance the ODE cannot show - it only tracks the mean).

Usage:
    python -m src.main reservoir_model [--reps 200] [--seed 0]
Outputs:
    outputs/reservoir_summary.csv, outputs/reservoir_timeseries.csv,
    outputs/reservoir_sensitivity.csv, outputs/reservoir_rank_stability.csv,
    outputs/reservoir_extinction.csv, outputs/reservoir_extinction_scale.csv,
    outputs/reservoir_mechanism.csv, outputs/reservoir_model.png,
    outputs/reservoir_sensitivity.png, outputs/reservoir_extinction.png
"""
from __future__ import annotations

import math
import os
from dataclasses import dataclass, field, replace

import numpy as np
from scipy.integrate import solve_ivp

from .lib import design, paths, plotting, stats

# initial condition vector order: [T, L, I, V]
NAMES = ["T", "L", "I", "V"]

# fraction of new infections blocked by suppressive ART
ART_BLOCK = 0.995
# days of cure intervention (Phase C, ART kept on) and of treatment interruption
CURE_DAYS = 730.0
ATI_DAYS = 730.0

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


def run_scenario(sc: Scenario, base: Params | None = None,
                 intervention_scale: dict[str, float] | None = None,
                 art_block: float = ART_BLOCK) -> dict:
    # base lets the sensitivity sweep perturb parameters; None = baseline
    P = base if base is not None else Params()
    # Phase A: untreated infection from a small inoculum to set point
    y = [1.0e6, 0.0, 0.0, 50.0]
    _, Y = integrate(y, P, 0, 365, n=200)
    y = Y[:, -1]
    setpoint = dict(zip(NAMES, y))

    # Phase B: suppressive ART for 2 years
    P_art = replace(P, art=art_block)
    _, Y = integrate(y, P_art, 365, 365 + 730, n=300)
    y = Y[:, -1]
    reservoir_on_art = y[1]

    # Phase C: ART + cure intervention for 2 years. intervention_scale
    # multiplies the scenario's own knob values (sensitivity sweep).
    P_cure = replace(P_art, **sc.intervention)
    if intervention_scale:
        P_cure = replace(P_cure, **{
            k: getattr(P_cure, k) * f
            for k, f in intervention_scale.items() if k in sc.intervention})
    tC, YC = integrate(y, P_cure, 1095, 1095 + CURE_DAYS, n=400)
    y = YC[:, -1]
    y_after_cure = y
    reservoir_after_cure = y[1]

    # Phase D: ATI - stop ART (and intervention), watch rebound
    P_ati = Params()
    tD, YD = integrate(y, P_ati, 1825, 1825 + ATI_DAYS, n=600)
    V = YD[3]
    rebound_idx = np.where(V > 1.0e3)[0]
    rebound_day = float(tD[rebound_idx[0]] - 1825) if len(rebound_idx) else float("nan")

    return {
        "scenario": sc.name,
        "setpoint_V": setpoint["V"],
        "setpoint_CD4": setpoint["T"],
        "reservoir_on_ART": reservoir_on_art,
        "reservoir_after_cure": reservoir_after_cure,
        "reservoir_log10_reduction_vs_ART": float(
            np.log10(max(reservoir_on_art, 1e-12)) - np.log10(max(reservoir_after_cure, 1e-12))),
        "rebound_day_after_ATI": rebound_day,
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


# --------------------------------------------- stochastic extinction layer
# The mean-field ODE hides discreteness: with a reservoir of a few cells,
# extinction is a chance event. We simulate the same model at the cell level
# during the cure phase. Free virus is fast (c = 23/day), so V is kept in
# quasi-steady state V ~ (p/c) I, and T is large enough to stay deterministic.

def qss_infection_rate(T: float, P: Params) -> float:
    """Per-infected-cell infection rate with V in quasi-steady state.

    (1-art)*k*T*V with V = (p/c)*I gives beta(T)*I.
    """
    return (1.0 - P.art) * P.k * (P.p / P.c) * T


def reduced_rhs(t, y, P: Params):
    """[T, L, I] mean field of the stochastic layer (V in quasi-steady state)."""
    T, L, infected = y
    T = max(T, 0.0)
    beta = qss_infection_rate(T, P)
    react = (1.0 - P.lock) * (P.r + P.lra) * L
    dT = P.lam - P.dT * T                       # infection loss on T is second order
    dL = P.alpha * beta * infected - (P.deltaL + P.edit) * L - react
    dI = ((1.0 - P.alpha) * beta - (P.deltaI + P.kill_boost + P.edit + P.ab_kill)) * infected + react
    return [dT, dL, dI]


def integrate_reduced(y0, P: Params, t0: float, t1: float, n: int = 100):
    """Deterministic control for the SSA: its mean should follow this ODE."""
    t_eval = np.linspace(t0, t1, n)
    sol = solve_ivp(reduced_rhs, (t0, t1), y0, args=(P,), method="LSODA",
                    t_eval=t_eval, rtol=1e-7, atol=1e-12)
    return sol.t, sol.y


def _simulate_one(rng, P: Params, T: float, latent: int, infected: int,
                  days: float) -> tuple[float, int, int]:
    """Exact SSA for one replicate; returns (time, L, I) at horizon or absorption.

    Events: L dies, L reactivates into I, I dies, I reinfects (I -> 2I),
    I seeds a new latent cell (I -> I + L). T relaxes to lam/dT between events.
    """
    t = 0.0
    T_inf = P.lam / P.dT
    while t < days and (latent > 0 or infected > 0):
        beta = qss_infection_rate(T, P)
        rates = (
            (P.deltaL + P.edit) * latent,                     # L -> dead
            (1.0 - P.lock) * (P.r + P.lra) * latent,          # L -> I (reactivation)
            (P.deltaI + P.kill_boost + P.edit + P.ab_kill) * infected,    # I -> dead
            (1.0 - P.alpha) * beta * infected,                # I -> 2I
            P.alpha * beta * infected,                       # I -> I + L
        )
        total = sum(rates)
        if total <= 0.0:
            break                                            # nothing can happen
        dt = rng.exponential(1.0 / total)
        if t + dt >= days:
            t = days
            break
        t += dt
        T = T_inf + (T - T_inf) * math.exp(-P.dT * dt)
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
    return t, latent, infected


def stochastic_extinction(P: Params, y0, days: float, n_rep: int = EXTINCTION_REPS,
                          seed: int = EXTINCTION_SEED) -> dict:
    """Cell-level probability that the latent reservoir goes extinct in ``days``.

    ``y0`` is [T, L, I] from the deterministic model; the ODE only knows
    means, so initial L and I counts are Poisson draws from those means.
    Extinction = both L and I reach 0 (the absorbing state = sterilising cure).
    """
    if n_rep < 1:
        raise ValueError("n_rep must be >= 1")
    rng = np.random.default_rng(seed)
    extinct = np.zeros(n_rep, dtype=bool)
    latent_end = np.zeros(n_rep)
    times = []
    for rep in range(n_rep):
        l0 = int(rng.poisson(max(y0[1], 0.0)))
        i0 = int(rng.poisson(max(y0[2], 0.0)))
        t, latent, infected = _simulate_one(rng, P, float(y0[0]), l0, i0, days)
        latent_end[rep] = latent
        extinct[rep] = latent == 0 and infected == 0
        if extinct[rep]:
            times.append(t)
    lo, hi = stats.bootstrap_ci(extinct.astype(float))
    return {"p_extinct": float(extinct.mean()), "ci_lo": lo, "ci_hi": hi,
            "mean_latent_end": float(latent_end.mean()),
            "median_extinction_day": float(np.median(times)) if times else float("nan")}


def extinction_table(n_rep: int = EXTINCTION_REPS,
                     seed: int = EXTINCTION_SEED) -> list[dict]:
    """Stochastic extinction per scenario, started from its post-cure state.

    The same seed is reused across scenarios (common random numbers) so the
    comparison is as paired as the differing initial means allow.
    """
    rows = []
    for sc in SCENARIOS:
        r = run_scenario(sc)
        out = stochastic_extinction(r["_P_cure"], r["_y_after_cure"][:3],
                                    CURE_DAYS, n_rep=n_rep, seed=seed)
        rows.append({"scenario": sc.name,
                     "mean_reservoir_after_cure": r["reservoir_after_cure"], **out})
    return rows


def extinction_scale_table(scales=EXTINCTION_SCALES,
                           n_rep: int = 50,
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
        T0, L0, I0 = r["_y_after_cure"][:3]
        for scale in scales:
            out = stochastic_extinction(r["_P_cure"], (T0, L0 * scale, I0 * scale),
                                        CURE_DAYS, n_rep=n_rep, seed=seed)
            rows.append({"scenario": sc.name, "scale": scale,
                         "p_extinct": out["p_extinct"], "ci_lo": out["ci_lo"],
                         "ci_hi": out["ci_hi"]})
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

    # stochastic extinction: how likely is the reservoir to die out by chance?
    ext_rows = extinction_table(n_rep=reps, seed=seed)
    _write_csv("reservoir_extinction.csv",
               ["scenario", "mean_reservoir_after_cure", "p_extinct", "ci_lo",
                "ci_hi", "mean_latent_end", "median_extinction_day"], ext_rows)

    # scale check: the SSA starts from a millilitre's reservoir, so show how
    # P(extinct) collapses when the same model is run at body scale
    scale_rows = extinction_scale_table(n_rep=min(reps, 50), seed=seed)
    _write_csv("reservoir_extinction_scale.csv",
               ["scenario", "scale", "p_extinct", "ci_lo", "ci_hi"], scale_rows)

    # ADCC mechanism: under ART the null is structural; without ART it moves
    mech_rows = adcc_mechanism_check()
    _write_csv("reservoir_mechanism.csv",
               ["art_block", "scenario", "reservoir_after_cure"], mech_rows)

    # plot
    plt = plotting.pyplot()

    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))
    for r in results:
        tD, YD = r["_phaseD"]
        axes[0].plot(tD - 1825, np.maximum(YD[3], 1e-2), label=r["scenario"])
        axes[1].plot(tD - 1825, np.maximum(YD[1], 1e-6), label=r["scenario"])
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
    _plot_extinction(plt, ext_rows)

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

    print(f"\n{'scenario':18s} {'mean_res_after':>14s} {'P(extinct)':>10s} "
          f"{'95% CI':>13s} {'median_d':>9s}")
    for r in ext_rows:
        print(f"{r['scenario']:18s} {r['mean_reservoir_after_cure']:14.3g} "
              f"{r['p_extinct']:10.2f} [{r['ci_lo']:.2f},{r['ci_hi']:.2f}] "
              f"{r['median_extinction_day']:9.1f}")

    print(f"\n{'scenario':18s} {'scale':>8s} {'P(extinct)':>10s} {'95% CI':>13s}")
    for r in scale_rows:
        print(f"{r['scenario']:18s} {r['scale']:8.0f} {r['p_extinct']:10.2f} "
              f"[{r['ci_lo']:.2f},{r['ci_hi']:.2f}]")
    print("\nADCC mechanism (reservoir after cure):")
    for r in mech_rows:
        print(f"  art {r['art_block']:.3f}  {r['scenario']:18s} "
              f"{r['reservoir_after_cure']:.4g}")
