"""Tests for the real-panel cocktail tool (network-free).

Covers tools/bnab_real_cocktails.py: the search-budget pool rule, the
vectorised combo evaluator (checked against src.bnab_coverage.evaluate_combo
as the oracle), the resistance consistency, and a regression for the
two-pass measurement filter.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import bnab_real_cocktails as bc  # noqa: E402
from src.bnab_coverage import THRESHOLD, Panel, evaluate_combo  # noqa: E402


def toy_panel(n_bnabs=4, n_strains=30, seed=0):
    rng = np.random.default_rng(seed)
    ic50 = rng.lognormal(0.0, 1.0, (n_bnabs, n_strains))
    ic50[rng.random(ic50.shape) < 0.1] = np.nan  # some missing cells
    classes = ["CD4bs", "CD4bs", "MPER", "MPER"][:n_bnabs]
    return Panel([f"ab{i}" for i in range(n_bnabs)], classes,
                 [f"s{i}" for i in range(n_strains)], ic50,
                 np.zeros((n_strains, 5), bool))


def test_pool_size_respects_budget():
    r = bc.pool_size(1000, 3, budget=1000)
    assert math.comb(r, 3) <= 1000
    assert math.comb(r + 1, 3) > 1000
    # never larger than the number of available bnAbs
    assert bc.pool_size(5, 3, budget=10 ** 9) == 5


def test_combo_stats_matches_evaluate_combo():
    # the oracle is the repo's own evaluator; it must pass on identical
    # inputs before the vectorised version is trusted
    panel = toy_panel()
    hit = panel.ic50 < THRESHOLD
    names = {c: i for i, c in enumerate(sorted(set(panel.classes)))}
    class_idx = np.array([names[c] for c in panel.classes])
    import itertools

    for k in (1, 2, 3):
        for combo in itertools.combinations(range(len(panel.bnabs)), k):
            cov, res = bc.combo_stats(hit, class_idx, combo)
            ev = evaluate_combo(panel, combo)
            assert cov == pytest.approx(ev["coverage"])
            assert res == pytest.approx(ev["escape_resilience"])


def test_regression_working_panel_keeps_only_bnabs_measured_on_kept_strains(monkeypatch):
    # A is measured only on s0/s1; B and C only on s2/s3. With a minimum of
    # 2, s0/s1 are dropped first, leaving A with no measurement at all - the
    # one-pass filter kept A and its NaN breadth poisoned the ranking.
    monkeypatch.setattr(bc, "MIN_BNAB_STRAINS", 2)
    monkeypatch.setattr(bc, "MIN_STRAIN_BNABS", 2)
    ic50 = np.full((3, 4), np.nan)
    ic50[0, 0:2] = 0.1     # A on s0, s1
    ic50[1, 2:4] = 0.2     # B on s2, s3
    ic50[2, 2:4] = 0.3     # C on s2, s3
    panel = Panel(["A", "B", "C"], ["CD4bs", "MPER", "V2 apex"],
                  ["s0", "s1", "s2", "s3"], ic50, np.zeros((4, 5), bool))
    # control: the old one-pass filter would keep A ...
    measured = panel.measured()
    keep_ab = measured.sum(axis=1) >= 2
    keep_st = measured.sum(axis=0) >= 2
    assert keep_ab[0] and measured[0, keep_st].sum() == 0
    # ... the two-pass filter does not
    sub = bc.working_panel(panel)
    assert sub.bnabs == ["B", "C"]
    assert sub.strains == ["s2", "s3"]


def test_resistance_bounds_zero_resistance_reproduces_coverage():
    panel = toy_panel()
    resistance = np.zeros(len(panel.bnabs))
    subtypes = np.array(["X"] * len(panel.strains))
    out = bc.check_combo(panel, (0, 2), resistance, subtypes)
    ev = evaluate_combo(panel, (0, 2))
    assert out["coverage_10"] == pytest.approx(ev["coverage"])
    assert out["coverage_optimistic"] == pytest.approx(ev["coverage"])
    assert out["coverage_pessimistic"] == pytest.approx(ev["coverage"])
