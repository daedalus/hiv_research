"""Tests for tools/timescale_spectrum.py (network-free).

The analytic Jacobian is checked against central differences of
reservoir_model.rhs (an independent oracle, itself first checked for step-size
convergence), the I/V eigenvalues against numpy's eigenvalues of the
hand-built 2x2 block, and the reduced latent rate against the full ODE's
cure-phase reduction.
"""
from __future__ import annotations

import math
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import timescale_spectrum as ts  # noqa: E402
from src import reservoir_model as rm  # noqa: E402


def fd_jacobian(P, y, h=1e-6):
    """Central-difference Jacobian of rhs: independent of the analytic one."""
    y = np.asarray(y, dtype=float)
    J = np.zeros((4, 4))
    for j in range(4):
        step = h * max(1.0, abs(y[j]))
        e = np.zeros(4)
        e[j] = step
        J[:, j] = (np.array(rm.rhs(0, y + e, P))
                   - np.array(rm.rhs(0, y - e, P))) / (2 * step)
    return J


STATE = [8.0e5, 30.0, 5.0, 200.0]
P_TOY = rm.Params(alpha=0.2, k=3.0e-8, art=0.5, lra=0.02, edit=0.05,
                  lock=0.5, kill_boost=0.3, ab_kill=0.01)


def test_fd_oracle_converges_on_itself():
    """Control: the finite-difference oracle is consistent before trusting it."""
    J1 = fd_jacobian(P_TOY, STATE, h=1e-6)
    J2 = fd_jacobian(P_TOY, STATE, h=5e-7)
    assert np.max(np.abs(J1 - J2)) < 1e-4


@pytest.mark.parametrize("P", [rm.Params(), P_TOY])
def test_jacobian_matches_finite_differences(P):
    y = np.array(STATE)
    assert np.max(np.abs(ts.jacobian(P, y) - fd_jacobian(P, y))) < 1e-4


def test_kill_i_hand_derived():
    P = rm.Params(deltaI=2.0, kill_boost=0.5, ab_kill=0.25, edit=0.125)
    assert ts.kill_i(P) == pytest.approx(2.875)


def test_effective_reproduction_hand_derived():
    # R = (1-alpha)(1-art) k T p / (c killI)
    P = rm.Params(alpha=0.0, k=1e-6, art=0.0, p=100.0, c=10.0, deltaI=1.0)
    assert ts.effective_reproduction(P, 1e5) == pytest.approx(1.0)
    assert ts.effective_reproduction(replace(P, alpha=0.5), 1e5) == pytest.approx(0.5)
    assert ts.effective_reproduction(replace(P, art=0.9), 1e5) == pytest.approx(0.1)


def test_iv_eigenvalues_match_block():
    P = rm.Params(alpha=0.1, k=2e-8, art=0.5, p=800.0, c=20.0,
                  deltaI=1.2, edit=0.05)
    T = 7.0e5
    block = np.array([[-(P.deltaI + P.edit), (1 - P.alpha) * (1 - P.art) * P.k * T],
                      [P.p, -P.c]])
    expected = np.sort(np.linalg.eigvals(block).real)
    assert np.allclose(np.sort(ts.iv_eigenvalues(P, T)), expected)


def test_growth_rate_is_zero_at_criticality():
    """R = 1 exactly (toy numbers) -> the slow I/V eigenvalue is exactly 0."""
    P = rm.Params(alpha=0.0, k=1e-6, art=0.0, p=100.0, c=10.0, deltaI=1.0)
    assert ts.effective_reproduction(P, 1e5) == pytest.approx(1.0)
    assert ts.growth_rate(P, 1e5) == pytest.approx(0.0, abs=1e-12)
    # doubling T makes the chain supercritical and the mode growing
    assert ts.growth_rate(P, 2e5) > 0.0


def test_ati_is_near_critical():
    """The ATI chain sits just above R = 1, so rebound time is 1/g sensitive.

    Pinned deliberately: if a parameter change moves R away from 1 this test
    fails and the ATI 'not identified' caveat must be revisited.
    """
    P = rm.ati_params(rm.Params())
    T = rm.Params().lam / rm.Params().dT          # 1e6 after suppressive ART
    R = ts.effective_reproduction(P, T)
    g = ts.growth_rate(P, T)
    assert 1.0 < R < 1.1
    assert 0.0 < g < 0.1
    assert 1.0 / g > 20.0                          # days; one e-fold of g


def test_predicted_dex_hand_derived():
    P = rm.Params(deltaL=0.2, edit=0.1, r=0.3, lra=0.4, lock=0.5)
    assert ts.predicted_dex(P, 100.0) == pytest.approx(0.65 * 100.0 / math.log(10))
    assert ts.predicted_dex(replace(P, lock=1.0), 100.0) == pytest.approx(
        0.3 * 100.0 / math.log(10))
    assert ts.predicted_dex(replace(P, edit=0.0, lra=0.0, lock=0.0),
                            100.0) == pytest.approx(0.5 * 100.0 / math.log(10))


def test_spectral_gap_hand_derived():
    J = np.diag([-23.0, -1.0, -1e-3, -1e-4])
    assert ts.spectral_gap(J) == pytest.approx(1e-4 / 23.0)


@pytest.mark.parametrize("name", ["ART only", "CRISPR excision"])
def test_cure_prediction_matches_full_model(name):
    """Outer solution lambda_L * days / ln10 vs the ODE's own reduction."""
    sc = next(s for s in rm.SCENARIOS if s.name == name)
    r = rm.run_scenario(sc)
    measured = math.log10(r["reservoir_on_ART"] / r["reservoir_after_cure"])
    predicted = ts.predicted_dex(r["_P_cure"], rm.CURE_DAYS)
    assert predicted == pytest.approx(measured, abs=0.1)


def test_timescale_rows_are_complete_and_finite():
    rows = ts.timescale_rows(scenarios=rm.SCENARIOS[:2])
    assert len(rows) == 4                    # cure + ATI per scenario
    for row in rows:
        for key, value in row.items():
            if key in ("predicted_dex", "measured_dex"):
                continue
            if isinstance(value, float):
                assert math.isfinite(value), (row["phase"], key)
        assert row["eps"] < 1e-3          # c vs the latent timescale
    cure = [r for r in rows if r["phase"] == "cure"]
    assert all(math.isfinite(r["predicted_dex"]) and math.isfinite(r["measured_dex"])
               for r in cure)
    ati = [r for r in rows if r["phase"] == "ATI"]
    assert all(math.isnan(r["measured_dex"]) for r in ati)  # dex is not an ATI quantity
    assert all(r["R"] > 1.0 for r in ati)    # the critical layer
