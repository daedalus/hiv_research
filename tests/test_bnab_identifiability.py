"""Network-free tests for the exact CATNAP cocktail optimiser in tools/."""
from __future__ import annotations

import itertools
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import bnab_identifiability as bx  # noqa: E402
from src.bnab_coverage import CLASSES, Panel, evaluate_combo  # noqa: E402


def toy_panel(hit_rows, classes) -> Panel:
    """Panel with a clean hit/miss matrix: 1 ug/mL when hit, 50 when not."""
    hit = np.array(hit_rows, dtype=bool)
    n_ab, n_st = hit.shape
    return Panel([f"ab{i}" for i in range(n_ab)], list(classes),
                 [f"s{j}" for j in range(n_st)],
                 np.where(hit, 1.0, 50.0),
                 np.zeros((n_st, len(CLASSES)), bool))


def brute_min_cover(hit) -> int | None:
    n_ab, n_st = hit.shape
    for k in range(n_ab + 1):
        for combo in itertools.combinations(range(n_ab), k):
            if all(any(hit[i, s] for i in combo) for s in range(n_st)):
                return k
    return None


def test_min_cover_matches_brute_force():
    rng = np.random.default_rng(0)
    checked = 0
    for _ in range(40):
        hit = rng.random((5, 7)) < 0.4
        panel = toy_panel(hit, ["A", "B", "A", "C", "B"])
        assert bx.min_cover_size(bx.strain_edges(panel)) == brute_min_cover(hit)
        checked += 1
    assert checked == 40


def test_minimum_covers_matches_brute_force():
    rng = np.random.default_rng(1)
    hit = rng.random((5, 6)) < 0.45
    panel = toy_panel(hit, ["A", "B", "A", "C", "B"])
    edges = bx.strain_edges(panel)
    k = bx.min_cover_size(edges)
    expected = {frozenset(c) for c in itertools.combinations(range(5), k)
                if all(any(hit[i, s] for i in c) for s in range(6))}
    assert set(bx.minimum_covers(edges, k)) == expected


def test_best_pair_matches_evaluate_combo():
    rng = np.random.default_rng(2)
    hit = rng.random((6, 9)) < 0.5
    panel = toy_panel(hit, ["A", "B", "B", "C", "C", "A"])
    pair = bx.best_pair(panel)
    evals = [evaluate_combo(panel, c) for c in itertools.combinations(range(6), 2)]
    assert pair["coverage"]["value"] == pytest.approx(
        max(e["coverage"] for e in evals))
    assert pair["durability"]["value"] == pytest.approx(
        max(e["durability_score"] for e in evals))


def test_best_triple_matches_evaluate_combo():
    rng = np.random.default_rng(3)
    hit = rng.random((6, 9)) < 0.5
    panel = toy_panel(hit, ["A", "A", "B", "C", "B", "C"])
    triple = bx.best_triple(panel)
    evals = [evaluate_combo(panel, c) for c in itertools.combinations(range(6), 3)]
    best_dur = max(e["durability_score"] for e in evals)
    assert triple["durability"]["value"] == pytest.approx(best_dur)
    assert triple["coverage"]["value"] == pytest.approx(
        max(e["coverage"] for e in evals))
    # the near-optimum count is exact while the kept top is not saturated
    for margin, count in triple["durability"]["within"].items():
        expected = sum(1 for e in evals if e["durability_score"] >= best_dur - margin)
        assert count == expected


def test_pair_winner_hand_computed():
    G = np.array([[3.0, 1.0, 0.0], [1.0, 3.0, 2.0], [0.0, 2.0, 3.0]])
    winner, value = bx.pair_winner(G, np.array(["A", "B", "B"]))
    # same-class pair (B, B) is excluded, so the best cross-class pair wins
    assert winner == ("A", "B") and value == 1.0
    winner, value = bx.pair_winner(G, np.array(["A", "B", "C"]))
    assert winner == ("B", "C") and value == 2.0


def test_class_pair_stats_hand_computed_and_seeded():
    # A hits s0, s1; B hits s0, s1, s2; C hits s3
    hit = np.array([[1, 1, 0, 0], [1, 1, 1, 0], [0, 0, 0, 1]], bool)
    panel = toy_panel(hit, ["A", "B", "C"])
    stats = bx.class_pair_stats(panel, reps=10, seed=3,
                                classes=np.array(["A", "B", "C"]))
    assert stats["observed"] == ("A", "B")
    assert stats["observed_value"] == pytest.approx(2 / 4)
    assert stats["best_by_class_pair"][("A", "B")] == pytest.approx(0.5)
    again = bx.class_pair_stats(panel, reps=10, seed=3,
                                classes=np.array(["A", "B", "C"]))
    assert again["observed"] == stats["observed"]
    assert again["bootstrap_winner_freq"] == stats["bootstrap_winner_freq"]
    assert again["permutation_mean"] == stats["permutation_mean"]


def test_pivotal_strain_hand_computed():
    # ab0 covers s0, s2; ab1 covers s1.  k = 2, and only s1 is pivotal:
    # without it ab0 alone covers everything.
    hit = np.array([[1, 0, 1], [0, 1, 0]], bool)
    edges = bx.strain_edges(toy_panel(hit, ["A", "B"]))
    assert bx.min_cover_size(edges) == 2
    assert bx.pivotal_strains(edges) == [1]


def test_bootstrap_is_seeded_and_in_range():
    hit = np.array([[1, 1, 0, 0], [1, 1, 1, 0], [0, 0, 0, 1]], bool)
    edges = bx.strain_edges(toy_panel(hit, ["A", "B", "C"]))
    first = bx.bootstrap_cover_sizes(edges, reps=20, seed=5)
    assert np.array_equal(first, bx.bootstrap_cover_sizes(edges, reps=20, seed=5))
    # a resample can make one bnAb sufficient, so 1 is legitimate; it can
    # never need more than the full panel's k = 2
    assert first.min() >= 1 and first.max() <= 2


def test_unhittable_edge_is_reported():
    edges = [frozenset({0}), frozenset()]
    assert bx.min_cover_size(edges) is None
    assert bx.minimum_covers(edges, 1) == []
    assert bx.pivotal_strains(edges) == []


def test_single_bnAb_covering_every_strain():
    hit = np.ones((1, 4), bool)
    panel = toy_panel(hit, ["A"])
    edges = bx.strain_edges(panel)
    assert bx.min_cover_size(edges) == 1
    assert bx.minimum_covers(edges, 1) == [frozenset({0})]


def test_same_class_pair_has_zero_durability():
    hit = np.array([[1, 1, 0], [1, 1, 1]], bool)
    panel = toy_panel(hit, ["A", "A"])
    assert bx.best_pair(panel)["durability"]["value"] == 0.0


def test_best_triple_top_matches_brute_force_order():
    rng = np.random.default_rng(4)
    hit = rng.random((6, 9)) < 0.5
    panel = toy_panel(hit, ["A", "A", "B", "C", "B", "C"])
    top = bx.best_triple(panel)["durability"]["top"]
    values = sorted((evaluate_combo(panel, c)["durability_score"], c)
                    for c in itertools.combinations(range(6), 3))[::-1]
    assert [v for v, _ in top] == pytest.approx([v for v, _ in values])
    assert {c for _, c in top} == {c for _, c in values}


def test_bootstrap_triple_winner_is_seeded_and_bounded():
    rng = np.random.default_rng(5)
    hit = rng.random((6, 9)) < 0.5
    panel = toy_panel(hit, ["A", "A", "B", "C", "B", "C"])
    candidates = bx.best_triple(panel)["durability"]["top"]
    first = bx.bootstrap_triple_winner(panel, candidates, reps=10, seed=2)
    again = bx.bootstrap_triple_winner(panel, candidates, reps=10, seed=2)
    assert first == again
    assert max(first.values()) <= 10
    assert set(first) <= {c for _, c in candidates}
