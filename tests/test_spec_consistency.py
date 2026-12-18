"""Differential test: Python implementation of bnAb coverage vs. the TLA+
specification in formal/Coverage.tla.

TLC verifies the spec on concrete panels. Here we check that
`src.bnab_coverage.evaluate_combo` computes exactly the quantities the spec
defines, across many small random panels and every antibody combination:

    Hit(c)       = { s in S : exists a in c, (a,s) in N }
    Resilient(c) = { s in Hit(c) : |{cls[a] : a in c, (a,s) in N}| >= 2 }
    coverage          = |Hit(c)| / |S|
    durability_score  = |Resilient(c)| / |S|
    escape_resilience = |Resilient(c)| / |Hit(c)|   (1 if Hit is empty)

It also re-checks the spec invariants P1-P4 in Python on the same panels.
"""
from __future__ import annotations

import itertools
import random

import numpy as np

from src import bnab_coverage as bc
from src.lib import stats


def spec_semantics(strains, antibodies, N, cls, combo):
    """Direct transcription of the TLA+ operators."""
    hit = {s for s in strains if any((a, s) in N for a in combo)}
    resilient = {s for s in hit
                 if len({cls[a] for a in combo if (a, s) in N}) >= 2}
    return hit, resilient


def make_panel(strains, antibodies, N, cls):
    ic50 = np.array([[0.1 if (a, s) in N else 50.0 for s in strains]
                     for a in antibodies])
    return bc.Panel(antibodies, [cls[a] for a in antibodies], strains,
                    ic50, np.zeros((len(strains), 3), bool))


def random_panel(rng: random.Random):
    n_ab = rng.randint(3, 6)
    n_s = rng.randint(3, 6)
    n_cls = rng.randint(2, 3)
    strains = [f"s{i}" for i in range(n_s)]
    antibodies = [f"a{i}" for i in range(n_ab)]
    classes = [f"C{j}" for j in range(n_cls)]
    cls = {a: rng.choice(classes) for a in antibodies}
    N = {(a, s) for a in antibodies for s in strains if rng.random() < 0.45}
    return strains, antibodies, N, cls


def test_python_matches_spec():
    rng = random.Random(1234)
    for _ in range(200):
        strains, antibodies, N, cls = random_panel(rng)
        panel = make_panel(strains, antibodies, N, cls)
        n = len(strains)
        combos = [c for k in range(len(antibodies) + 1)
                  for c in itertools.combinations(antibodies, k)]
        index = {a: i for i, a in enumerate(antibodies)}
        for combo in combos:
            hit, res = spec_semantics(strains, antibodies, N, cls, combo)
            r = bc.evaluate_combo(panel, tuple(index[a] for a in combo))
            assert abs(r["coverage"] - len(hit) / n) < 1e-12
            assert abs(r["durability_score"] - len(res) / n) < 1e-12
            expected_res = 1.0 if not hit else len(res) / len(hit)
            assert abs(r["escape_resilience"] - expected_res) < 1e-12


def test_spec_invariants_hold_in_python():
    """P1-P4 re-checked on random panels (TLC checks them on fixed panels)."""
    rng = random.Random(99)
    for _ in range(100):
        strains, antibodies, N, cls = random_panel(rng)
        combos = [set(c) for k in range(len(antibodies) + 1)
                  for c in itertools.combinations(antibodies, k)]
        # one key and one spec call per combination, reused by both metrics
        keys = [frozenset(c) for c in combos]
        sem = {k: spec_semantics(strains, antibodies, N, cls, k) for k in keys}
        hit = {k: v[0] for k, v in sem.items()}
        res = {k: v[1] for k, v in sem.items()}
        for c1, k1 in zip(combos, keys):
            # P3: resilient subset of covered
            assert res[k1] <= hit[k1]
            # P4: resilient <=> hit by >= 2 classes
            expected = {s for s in strains
                        if len({cls[a] for a in c1 if (a, s) in N}) >= 2}
            assert res[k1] == expected
            for c2, k2 in zip(combos, keys):
                if c1 <= c2:
                    # P1, P2: monotonicity
                    assert hit[k1] <= hit[k2]
                    assert res[k1] <= res[k2]


# ---------------------------------------------------------------- resistance bounds
def spec_resistance_covered(N, r, D, combo, strain):
    """Direct transcription of Coverage.tla's resistance-bounds operators.

    Returns (optimistic, pessimistic, sensitive) covered numerators over
    D^|hitters|, exactly as the spec defines them.
    """
    hitters = [a for a in combo if (a, strain) in N]
    if not hitters:
        return 0, 0, 0
    denom = D ** len(hitters)
    prod = 1
    for a in hitters:
        prod *= r[a]
    mx = max(r[a] for a in hitters)
    return denom - prod, denom - mx * D ** (len(hitters) - 1), denom


def test_resistance_bounds_match_spec():
    """resistance_bounds equals the spec transcription for f = r/D."""
    rng = random.Random(7)
    D = 4
    for _ in range(40):
        strains, antibodies, N, cls = random_panel(rng)
        panel = make_panel(strains, antibodies, N, cls)
        r = {a: rng.randint(0, D) for a in antibodies}
        weights = np.array([rng.random() + 0.01 for _ in strains])
        index = {a: i for i, a in enumerate(antibodies)}
        combos = [c for k in range(len(antibodies) + 1)
                  for c in itertools.combinations(antibodies, k)]
        f = np.array([r[a] / D for a in antibodies])
        for combo in combos:
            got = bc.resistance_bounds(panel, tuple(index[a] for a in combo), f, weights)
            opt = pes = 0.0
            for w, s in zip(weights, strains):
                o, p, _ = spec_resistance_covered(N, r, D, combo, s)
                den = D ** len([a for a in combo if (a, s) in N])  # D^0 = 1
                opt += w * o / den
                pes += w * p / den
            wsum = weights.sum()
            assert np.isclose(got["coverage_optimistic"], opt / wsum)
            assert np.isclose(got["coverage_pessimistic"], pes / wsum)


def test_resistance_invariants_hold_in_python():
    """P5-P7 re-checked on random panels (TLC checks them on Panel3)."""
    rng = random.Random(11)
    D = 4
    for _ in range(40):
        strains, antibodies, N, cls = random_panel(rng)
        panel = make_panel(strains, antibodies, N, cls)
        r = {a: rng.randint(0, D) for a in antibodies}
        r2 = {a: rng.randint(r[a], D) for a in antibodies}
        weights = np.array([rng.random() + 0.01 for _ in strains])
        index = {a: i for i, a in enumerate(antibodies)}
        f = np.array([r[a] / D for a in antibodies])
        f2 = np.array([r2[a] / D for a in antibodies])
        for k in range(len(antibodies) + 1):
            for combo in itertools.combinations(antibodies, k):
                idx = tuple(index[a] for a in combo)
                b1 = bc.resistance_bounds(panel, idx, f, weights)
                b2 = bc.resistance_bounds(panel, idx, f2, weights)
                # P5: the two assumptions bracket the resistance-free coverage
                assert b1["coverage_pessimistic"] <= b1["coverage_optimistic"] + 1e-12
                assert b1["coverage_optimistic"] <= b1["coverage_sensitive"] + 1e-12
                # P7: more resistance never increases coverage
                assert b2["coverage_optimistic"] <= b1["coverage_optimistic"] + 1e-12
                assert b2["coverage_pessimistic"] <= b1["coverage_pessimistic"] + 1e-12
        # P6: zero resistance reproduces the sensitive coverage (evaluate_combo
        # is unweighted, so compare with uniform weights)
        zero = bc.resistance_bounds(panel, tuple(range(len(antibodies))), np.zeros(len(antibodies)))
        exact = bc.evaluate_combo(panel, tuple(range(len(antibodies))))
        assert np.isclose(zero["coverage_optimistic"], exact["coverage"])
        assert np.isclose(zero["coverage_pessimistic"], exact["coverage"])


# ---------------------------------------------------------------- escape selection
def spec_bh_called(p, alpha_num, alpha_den, PDEN):
    """Transcription of EscapeSelection.tla: step-up threshold over distinct p."""
    m = len(p)
    order = sorted(range(m), key=lambda v: p[v])
    step_up = [i for i in range(1, m + 1)
               if p[order[i - 1]] * m * alpha_den < i * alpha_num * PDEN]
    k = max(step_up) if step_up else 0
    return {v for v in range(m) if order.index(v) + 1 <= k}


def spec_q(p, rank, PDEN):
    """Exact q at a rank: min_{j >= rank} p_(j) * m / j as a Fraction."""
    from fractions import Fraction
    m = len(p)
    order = sorted(range(m), key=lambda v: p[v])
    return min(Fraction(p[order[j - 1]] * m, j * PDEN) for j in range(rank, m + 1))


def test_bh_matches_spec_step_up():
    """stats.bh_qvalues equals the spec's exact q-value and step-up calls.

    At an exact boundary (q == alpha) float rounding decides the strict
    comparison, so the called set is only compared away from it.
    """
    rng = random.Random(3)
    PDEN = 100
    for _ in range(300):
        m = rng.randint(1, 8)
        p = rng.sample(range(1, PDEN + 1), m)  # distinct, like the spec
        q = stats.bh_qvalues(np.array(p) / PDEN)
        order = sorted(range(m), key=lambda v: p[v])
        for rank, v in enumerate(order, 1):
            assert abs(q[v] - float(spec_q(p, rank, PDEN))) <= 1e-12
        for alpha_num, alpha_den in ((1, 100), (1, 10), (5, 100)):
            alpha = alpha_num / alpha_den
            if any(abs(qq - alpha) <= 1e-9 for qq in q):
                continue  # boundary: exact and float decisions may differ
            called = {i for i in range(m) if q[i] < alpha}
            assert called == spec_bh_called(p, alpha_num, alpha_den, PDEN), (p, alpha_num)


def test_bh_matches_spec_empty():
    assert len(stats.bh_qvalues(np.array([]))) == 0
    assert spec_bh_called([], 1, 10, 100) == set()


def test_bh_qvalues_monotone_with_ties():
    # ties share a q and q is monotone in p (I2 beyond the distinct-p spec)
    p = np.array([0.3, 0.1, 0.1, 0.2, 0.5])
    q = stats.bh_qvalues(p)
    order = np.argsort(p, kind="stable")
    assert np.all(np.diff(q[order]) >= -1e-12)
    assert q[1] == q[2]
