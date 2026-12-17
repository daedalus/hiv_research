"""Differential test: Python implementation of bnAb coverage vs. the TLA+
specification in specs/Coverage.tla.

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
        hit = {frozenset(c): spec_semantics(strains, antibodies, N, cls, c)[0]
               for c in map(frozenset, combos)}
        res = {frozenset(c): spec_semantics(strains, antibodies, N, cls, c)[1]
               for c in map(frozenset, combos)}
        for c1 in combos:
            # P3: resilient subset of covered
            assert res[frozenset(c1)] <= hit[frozenset(c1)]
            # P4: resilient <=> hit by >= 2 classes
            expected = {s for s in strains
                        if len({cls[a] for a in c1 if (a, s) in N}) >= 2}
            assert res[frozenset(c1)] == expected
            for c2 in combos:
                if c1 <= c2:
                    # P1, P2: monotonicity
                    assert hit[frozenset(c1)] <= hit[frozenset(c2)]
                    assert res[frozenset(c1)] <= res[frozenset(c2)]
