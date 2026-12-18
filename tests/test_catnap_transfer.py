"""Network-free tests for the CATNAP transfer tool in tools/."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import catnap_transfer as ct  # noqa: E402

# perfectly nested: row i hits a prefix of the strains
NESTED = np.array([[1, 1, 1, 1],
                   [1, 1, 1, 0],
                   [1, 1, 0, 0],
                   [1, 0, 0, 0]], bool)
CHECKER = np.array([[1, 0, 1, 0],
                    [0, 1, 0, 1],
                    [1, 0, 1, 0],
                    [0, 1, 0, 1]], bool)


def test_score_labels_hand_computed():
    # one train strain, one held-out strain: breadth [1, 0] vs labels [0, 1]
    hit = np.array([[1, 0], [0, 1]], bool)
    scores, labels = ct.score_labels(hit, 1, np.array([0]), np.array([1]))
    assert scores.tolist() == [1.0, 0.0] and labels.tolist() == [0, 1]
    # axis 0: difficulty [1, 0] repeated over the held-out bnAb
    scores, labels = ct.score_labels(hit, 0, np.array([0]), np.array([1]))
    assert scores.tolist() == [1.0, 0.0] and labels.tolist() == [0, 1]


def test_half_split_is_a_partition():
    a, b = ct.half_split(9, np.random.default_rng(0))
    assert len(a) == 4 and len(b) == 5
    assert sorted(a.tolist() + b.tolist()) == list(range(9))


def test_transfer_auc_exact_on_a_two_by_two():
    hit = np.array([[1, 0], [0, 1]], bool)

    class FixedRng:
        def permutation(self, n):
            return np.arange(n)

    # train strain 0, held-out strain 1: breadth [1, 0] vs labels [0, 1]
    assert ct.transfer_auc(hit, 1, FixedRng()) == pytest.approx(0.0)
    # train bnAb 0, held-out bnAb 1: difficulty [1, 0], labels [0, 1] -> AUC 0
    assert ct.transfer_auc(hit, 0, FixedRng()) == pytest.approx(0.0)


def test_nested_matrix_transfers_better_than_checkerboard():
    nested = np.mean([ct.transfer_distribution(NESTED, axis, 50, seed=1).mean()
                      for axis in (0, 1)])
    checker = np.mean([ct.transfer_distribution(CHECKER, axis, 50, seed=1).mean()
                       for axis in (0, 1)])
    assert nested > 0.65
    assert 0.2 < checker < 0.5   # a modular matrix is anti-predictive
    assert nested > checker


def test_shuffled_scores_are_at_chance():
    values = ct.transfer_distribution(NESTED, 1, 100, seed=2, shuffle=True)
    assert values.mean() == pytest.approx(0.5, abs=0.05)


def test_compression_rho_is_one_for_a_nested_matrix():
    rng = np.random.default_rng(0)
    assert 0.9 < ct.compression_rho(NESTED, 2, rng) <= 1.0


def test_distributions_are_seeded():
    first = ct.transfer_distribution(NESTED, 1, 20, seed=7)
    assert np.array_equal(first, ct.transfer_distribution(NESTED, 1, 20, seed=7))
    assert not np.array_equal(first, ct.transfer_distribution(NESTED, 1, 20, seed=8))


def test_pair_durability_hand_computed():
    hit = np.array([[1, 1, 0], [0, 1, 0]], bool)
    classes = np.array(["A", "B"])
    # the pair co-hits only strain 1: 1/3 over all strains, 1.0 over {1}
    assert ct.pair_durability(hit, classes, [0, 1, 2])[0] == pytest.approx(1 / 3)
    assert ct.pair_durability(hit, classes, [1])[0] == pytest.approx(1.0)


def test_select_strains_prefers_the_discriminating_strain():
    hit = np.array([[1, 0, 0], [1, 0, 0], [0, 0, 0]], bool)
    classes = np.array(["A", "B", "A"])
    # only strain 0 makes the A-B pair look better than same-class pairs
    assert ct.select_strains(hit, classes, [0, 1, 2], 1) == [0]
    chosen = ct.select_strains(hit, classes, [0, 1, 2], 2)
    assert chosen[0] == 0 and len(set(chosen)) == 2


def test_cocktail_compression_keys_and_ranges():
    hit = np.random.default_rng(0).random((6, 8)) < 0.5
    classes = np.array(["A", "B", "C", "A", "B", "C"])
    result = ct.cocktail_compression(hit, classes, splits=5)
    assert set(result) == {"h1_rho_mean", "h1_rho_lo", "h1_rho_hi",
                           "h1_rho_min", "h1_n_valid", "h2_winner_match"}
    assert result["h1_n_valid"] >= 1
    assert -1.0 <= result["h1_rho_mean"] <= 1.0
    assert 0.0 <= result["h2_winner_match"] <= 1.0


def test_regression_select_strains_all_tied_candidates():
    # two same-class bnAbs make every durability value (and every Spearman)
    # zero or nan; the selector must still return m distinct strains
    hit = np.array([[1, 1, 0], [1, 0, 1]], bool)
    classes = np.array(["A", "A"])
    chosen = ct.select_strains(hit, classes, [0, 1], 5)
    assert len(chosen) == hit.shape[1] and len(set(chosen)) == hit.shape[1]
