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

Usage:
    python -m src.reservoir_model
Outputs:
    outputs/reservoir_summary.csv, outputs/reservoir_timeseries.csv,
    outputs/reservoir_model.png
"""
from __future__ import annotations

import os
from dataclasses import dataclass, field, replace

import numpy as np
from scipy.integrate import solve_ivp

OUT = os.path.join(os.path.dirname(__file__), "..", "outputs")

# initial condition vector order: [T, L, I, V]
NAMES = ["T", "L", "I", "V"]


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
    edit: float = 0.0      # CRISPR proviral-excision rate on L and I (/day)
    lock: float = 0.0      # fraction reduction of reactivation (block-and-lock, 0..1)


def rhs(t, y, P: Params):
    T, L, I, V = y
    T = max(T, 0.0)
    V = max(V, 0.0)
    inf_eff = (1.0 - P.art) * P.k * T * V          # ART blocks new infection
    react = (1.0 - P.lock) * (P.r + P.lra) * L     # reactivation (block-and-lock reduces)
    killI = P.deltaI + P.kill_boost
    dT = P.lam - P.dT * T - P.k * T * V
    dL = P.alpha * inf_eff - P.deltaL * L - react - P.edit * L
    dI = (1.0 - P.alpha) * inf_eff + react - killI * I - P.edit * I
    dV = P.p * I - P.c * V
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
    Scenario("Combination", "Excision + partial reactivation + killing.",
             {"edit": 0.01, "lra": 0.005, "kill_boost": 0.5}),
]


def run_scenario(sc: Scenario) -> dict:
    # Phase A: untreated infection from a small inoculum to set point
    P = Params()
    y = [1.0e6, 0.0, 0.0, 50.0]
    _, Y = integrate(y, P, 0, 365, n=200)
    y = Y[:, -1]
    setpoint = dict(zip(NAMES, y))

    # Phase B: suppressive ART for 2 years
    P_art = replace(P, art=0.995)
    _, Y = integrate(y, P_art, 365, 365 + 730, n=300)
    y = Y[:, -1]
    reservoir_on_art = y[1]

    # Phase C: ART + cure intervention for 2 years
    P_cure = replace(P_art, **sc.intervention)
    tC, YC = integrate(y, P_cure, 1095, 1095 + 730, n=400)
    y = YC[:, -1]
    reservoir_after_cure = y[1]

    # Phase D: ATI - stop ART (and intervention), watch rebound
    P_ati = Params()
    tD, YD = integrate(y, P_ati, 1825, 1825 + 730, n=600)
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
    }


def main() -> None:
    os.makedirs(OUT, exist_ok=True)
    results = [run_scenario(sc) for sc in SCENARIOS]

    # summary csv
    keys = ["scenario", "setpoint_V", "setpoint_CD4", "reservoir_on_ART",
            "reservoir_after_cure", "reservoir_log10_reduction_vs_ART",
            "rebound_day_after_ATI"]
    with open(os.path.join(OUT, "reservoir_summary.csv"), "w") as fh:
        fh.write(",".join(keys) + "\n")
        for r in results:
            row = []
            for k in keys:
                v = r[k]
                row.append(v if isinstance(v, str) else f"{v:.5g}")
            fh.write(",".join(row) + "\n")

    # long timeseries (phase C+D) for plotting / reuse
    with open(os.path.join(OUT, "reservoir_timeseries.csv"), "w") as fh:
        fh.write("scenario,phase,day,CD4,latent,infected,virus\n")
        for r in results:
            for phase, key in (("cure", "_phaseC"), ("ATI", "_phaseD")):
                t, Y = r[key]
                for j in range(len(t)):
                    fh.write(f"{r['scenario']},{phase},{t[j]:.1f},"
                             f"{Y[0,j]:.4g},{Y[1,j]:.4g},{Y[2,j]:.4g},{Y[3,j]:.4g}\n")

    # plot
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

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
    fig.savefig(os.path.join(OUT, "reservoir_model.png"), dpi=140)
    plt.close(fig)

    print(f"{'scenario':18s} {'res_on_ART':>11s} {'res_after':>11s} "
          f"{'log10↓':>7s} {'rebound_d':>10s}")
    for r in results:
        print(f"{r['scenario']:18s} {r['reservoir_on_ART']:11.3g} "
              f"{r['reservoir_after_cure']:11.3g} "
              f"{r['reservoir_log10_reduction_vs_ART']:7.2f} "
              f"{r['rebound_day_after_ATI']:10.1f}")


if __name__ == "__main__":
    main()
