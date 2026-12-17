"""Tests for the Plackett-Burman screen of the reservoir parameters."""
from __future__ import annotations

import pytest

from src import reservoir_model as rm


def test_screen_ranks_every_sweep_parameter():
    ranked = rm.screen_parameters()
    assert {name for name, _ in ranked} == set(rm.SWEEP_PARAMS)
    # sorted by magnitude, so reading it top-down is the ranking
    assert [abs(e) for _, e in ranked] == sorted((abs(e) for _, e in ranked), reverse=True)


def test_screen_control_on_a_constant_response(monkeypatch):
    # control against itself: a response that ignores the config has zero effects
    monkeypatch.setattr(
        rm, "run_scenario",
        lambda sc, base=None: {"reservoir_log10_reduction_vs_ART": 1.0})
    assert all(e == pytest.approx(0.0) for _, e in rm.screen_parameters())
