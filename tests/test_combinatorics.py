"""Combinatorics and number theory helpers (src/lib/combinatorics.py).

The OEIS checks are the oracle: counting code produces integer sequences, and
the tests compare them with the closed-form sequences OEIS documents
(A000045 Fibonacci, A000073 Tribonacci, A007318 Pascal).
"""
from __future__ import annotations

import itertools
import math
from fractions import Fraction

import numpy as np
import pytest

from src.lib import combinatorics as comb


# ------------------------------------------------------------- hitting sets
def _brute_transversals(edges):
    elems = sorted(set().union(*edges)) if edges else []
    hits = []
    for r in range(len(elems) + 1):
        for t in itertools.combinations(elems, r):
            t = frozenset(t)
            if all(t & e for e in edges):
                hits.append(t)
    return sorted((t for t in hits if not any(u < t for u in hits)),
                  key=lambda t: (len(t), sorted(t)))


def test_minimal_transversals_matches_brute_force():
    rng = np.random.default_rng(0)
    for _ in range(20):
        edges = [frozenset(rng.integers(0, 5, size=int(rng.integers(1, 4))).tolist())
                 for _ in range(int(rng.integers(1, 5)))]
        assert comb.minimal_transversals(edges) == _brute_transversals(edges)


def test_minimal_transversals_edge_cases():
    # no edges: the empty set is the only transversal
    assert comb.minimal_transversals([]) == [frozenset()]
    # an empty edge can never be hit
    assert comb.minimal_transversals([frozenset()]) == []
    # duplicates collapse; the output is minimal and ordered
    assert comb.minimal_transversals(
        [frozenset({1, 2}), frozenset({1, 2})]) == [frozenset({1}), frozenset({2})]
    assert comb.minimal_transversals(
        [frozenset({1, 2}), frozenset({2, 3})]) == [frozenset({2}), frozenset({1, 3})]


def test_minimum_hitting_set_is_valid_and_smallest():
    rng = np.random.default_rng(1)
    for _ in range(20):
        edges = [frozenset(rng.integers(0, 6, size=int(rng.integers(1, 4))).tolist())
                 for _ in range(int(rng.integers(1, 5)))]
        best = comb.minimum_hitting_set(edges)
        assert all(best & e for e in edges)
        assert len(best) == min(len(t) for t in _brute_transversals(edges))


def test_minimum_hitting_set_edge_cases():
    assert comb.minimum_hitting_set([]) == frozenset()
    assert comb.minimum_hitting_set(
        [frozenset({1, 2}), frozenset({1, 2})]) == frozenset({1})
    with pytest.raises(ValueError):
        comb.minimum_hitting_set([frozenset()])


# ------------------------------------------------------------ orbit counting
def _brute_orbits(mult, k):
    """Orbits of k-subsets under permutation within classes, by canonical form."""
    items = [c for c, m in enumerate(mult) for _ in range(m)]
    return len({tuple(sum(1 for i in s if items[i] == c)
                     for c in range(len(mult)))
                for s in itertools.combinations(range(len(items)), k)})


def test_orbit_subset_count_matches_brute_force():
    for mult in ([2, 2], [2, 1, 3], [4], [1, 1, 1]):
        for k in range(sum(mult) + 1):
            assert comb.orbit_subset_count(mult, k) == _brute_orbits(mult, k)


def test_orbit_subset_count_edge_cases():
    assert comb.orbit_subset_count([], 0) == 1
    assert comb.orbit_subset_count([], 1) == 0
    assert comb.orbit_subset_count([2], 3) == 0
    assert comb.orbit_subset_count([2], -1) == 0


# --------------------------------------------- weighted automaton counts (GJ)
def test_avoid_counts_matches_enumeration():
    # exact weighted count over all words, small n (overlaps included)
    motifs = ["01", "11"]
    weights = {"0": Fraction(1, 3), "1": Fraction(2, 3)}
    for n in range(5):
        expected = Fraction(0)
        for word in itertools.product("01", repeat=n):
            word = "".join(word)
            if not any(m in word for m in motifs):
                w = Fraction(1)
                for ch in word:
                    w *= weights[ch]
                expected += w
        assert comb.avoid_counts(motifs, n, weights) == expected


def test_oeis_avoid_counts_fibonacci_and_tribonacci():
    # A000045: binary strings avoiding "11" are Fibonacci(n + 2)
    def fib(n):
        a, b = 0, 1
        for _ in range(n):
            a, b = b, a + b
        return a

    # A000073: binary strings avoiding "111" are Tribonacci(n + 3)
    def trib(n):
        t = [0, 0, 1]
        while len(t) <= n:
            t.append(t[-1] + t[-2] + t[-3])
        return t[n]

    for n in range(10):
        assert comb.avoid_counts(["11"], n, {"0": 1, "1": 1}) == fib(n + 2)
        assert comb.avoid_counts(["111"], n, {"0": 1, "1": 1}) == trib(n + 3)


def test_avoid_counts_edge_cases():
    assert comb.avoid_counts(["1"], 0, {"0": 1, "1": 1}) == 1
    assert comb.avoid_counts(["1"], 3, {"0": 1, "1": 1}) == 1
    assert comb.avoid_counts([], 3, {"0": 1, "1": 1}) == 8
    # a zero weight is allowed (a letter that cannot occur)
    assert comb.avoid_counts(["1"], 2, {"0": 1, "1": 0}) == 1
    with pytest.raises(ValueError):
        comb.avoid_counts([""], 3, {"0": 1})
    with pytest.raises(ValueError):
        comb.avoid_counts(["2"], 3, {"0": 1})
    with pytest.raises(ValueError):
        comb.avoid_counts(["1"], -1, {"1": 1})
    with pytest.raises(ValueError):
        comb.avoid_counts(["1"], 3, {"0": 0, "1": 0})


# ------------------------------------------------------- longest-run oracle
def _brute_longest_run(n, p, max_run):
    p = Fraction(p)
    q = 1 - p
    masses = [Fraction(0)] * (max_run + 1)
    for word in itertools.product("MX", repeat=n):
        best = run = 0
        for ch in word:
            run = run + 1 if ch == "M" else 0
            best = max(best, run)
        w = Fraction(1)
        for ch in word:
            w *= p if ch == "M" else q
        masses[min(best, max_run)] += w
    return masses


def test_longest_run_distribution_matches_enumeration():
    for n, p, max_run in ((6, Fraction(1, 3), 4), (5, Fraction(1, 2), 3),
                          (4, Fraction(1, 5), 2)):
        dist = comb.longest_run_distribution(n, p, max_run)
        assert sum(dist) == 1
        assert dist == _brute_longest_run(n, p, max_run)


def test_longest_run_distribution_edge_cases():
    assert comb.longest_run_distribution(0, Fraction(1, 2), 3) == [1, 0, 0, 0]
    assert comb.longest_run_distribution(4, 1, 2) == [0, 0, 1]
    with pytest.raises(ValueError):
        comb.longest_run_distribution(3, 0, 2)
    with pytest.raises(ValueError):
        comb.longest_run_distribution(3, Fraction(1, 2), 0)


# ---------------------------------------------------------------------- NTT
def test_ntt_convolution_matches_naive():
    rng = np.random.default_rng(2)
    for _ in range(5):
        a = rng.integers(0, 100, size=int(rng.integers(1, 8))).tolist()
        b = rng.integers(0, 100, size=int(rng.integers(1, 8))).tolist()
        assert comb.ntt_convolution(a, b) == [int(x) for x in np.convolve(a, b)]


def test_ntt_convolution_binomial_row_wraps_exactly():
    # (1 + x)^m: A007318; coefficients above the modulus wrap exactly
    m = 40
    row = [1]
    for _ in range(m):
        row = comb.ntt_convolution(row, [1, 1])
    assert row == [math.comb(m, i) % comb.NTT_MOD for i in range(m + 1)]


def test_ntt_convolution_edge_cases():
    assert comb.ntt_convolution([], [1, 2]) == []
    assert comb.ntt_convolution([5], [7]) == [35]
    # negative residues are rejected rather than silently reinterpreted
    assert comb.ntt_convolution([comb.NTT_MOD - 1], [comb.NTT_MOD - 1]) == [1]
    with pytest.raises(ValueError):
        comb.ntt_convolution([-1], [1])


def test_minimal_transversals_max_size_prunes():
    edges = [frozenset({1, 2}), frozenset({2, 3}), frozenset({3, 4})]
    full = comb.minimal_transversals(edges)
    for cap in (1, 2, 3):
        assert comb.minimal_transversals(edges, max_size=cap) == [
            t for t in full if len(t) <= cap]
    with pytest.raises(ValueError):
        comb.minimal_transversals(edges, max_size=0)
