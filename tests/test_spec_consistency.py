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

import glob
import itertools
import os
import random
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]

import pandas as pd

from src import bnab_coverage as bc
from src import env_vulnerability as ev
from src import dms_validation as dv
from src.lib import align, env, io, paths, stats, structure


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
    mn = min(r[a] for a in hitters)
    total = sum(r[a] for a in hitters)
    return (denom - max(0, total - (len(hitters) - 1) * D) * D ** (len(hitters) - 1),
            denom - mn * D ** (len(hitters) - 1),
            denom)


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
                # P5: the sharp bracket nests inside the resistance-free coverage
                assert b1["coverage_pessimistic"] <= b1["coverage_optimistic"] + 1e-12
                assert b1["coverage_optimistic"] <= b1["coverage_sensitive"] + 1e-12
                # the independence model is strictly inside, never an endpoint
                assert b1["coverage_pessimistic"] <= b1["coverage_independent"] + 1e-12
                assert b1["coverage_independent"] <= b1["coverage_optimistic"] + 1e-12
                # P7: more resistance never increases coverage
                assert b2["coverage_optimistic"] <= b1["coverage_optimistic"] + 1e-12
                assert b2["coverage_pessimistic"] <= b1["coverage_pessimistic"] + 1e-12
        # P6: zero resistance reproduces the sensitive coverage (evaluate_combo
        # is unweighted, so compare with uniform weights)
        zero = bc.resistance_bounds(panel, tuple(range(len(antibodies))), np.zeros(len(antibodies)))
        exact = bc.evaluate_combo(panel, tuple(range(len(antibodies))))
        assert np.isclose(zero["coverage_optimistic"], exact["coverage"])
        assert np.isclose(zero["coverage_pessimistic"], exact["coverage"])


def test_resistance_joint_panel_matches_spec():
    """CoveragePanel4: per-strain resistance endpoints are pointwise only.

    Transcribes CoverageJoint.tla's exhaustive joint enumeration on the
    concrete panel (2 strains, D = 4, mass 2, r = (3, 1), a1 hits both
    strains, a2 only s1): the enumerated joint range must equal the library
    LP bracket exactly, and both per-strain means lie outside it.
    """
    D, mass = 4, 2
    strains, antibodies = ["s1", "s2"], ["a1", "a2"]
    N = {("a1", "s1"), ("a1", "s2"), ("a2", "s1")}
    r = {"a1": 3, "a2": 1}
    panel = make_panel(strains, antibodies, N, {"a1": "X", "a2": "Y"})
    hitters = {s: [a for a in antibodies if (a, s) in N] for s in strains}
    cells = [(s, frozenset(F)) for s in strains
             for k in range(len(hitters[s]) + 1)
             for F in itertools.combinations(hitters[s], k)]
    joints = []
    for counts in itertools.product(range(mass + 1), repeat=len(cells)):
        m = dict(zip(cells, counts))
        if any(sum(c for (s, _), c in m.items() if s == t) != mass
               for t in strains):
            continue
        if any(sum(c for (_, F), c in m.items() if a in F) != r[a]
               for a in antibodies):
            continue
        joints.append(D - sum(m[(s, frozenset(hitters[s]))] for s in strains))
    assert set(joints) == {1, 2}          # the panel's JointRange pin

    f = np.array([r[a] / D for a in antibodies])
    out = bc.resistance_bounds(panel, (0, 1), f)
    assert out["coverage_pessimistic"] == pytest.approx(0.5)
    assert out["coverage_optimistic"] == pytest.approx(0.625)
    assert out["coverage_sharp_pessimistic"] == pytest.approx(min(joints) / D)
    assert out["coverage_sharp_optimistic"] == pytest.approx(max(joints) / D)
    assert min(joints) / D < out["coverage_pessimistic"] - 1e-12
    assert max(joints) / D < out["coverage_optimistic"] - 1e-12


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


# ---------------------------------------------------------------- env robustness
def spec_cluster_inputs(ref, M, labels, min_cluster):
    """Transcription of EnvRobust.tla's inputs from a residue matrix.

    hasData is the code's `ok` (>= 3 valid sequences, reference residue known)
    and conserved is num/den >= 17/20, compared exactly like the spec.
    """
    well = {c for c in set(labels.tolist())
            if (labels == c).sum() >= min_cluster}
    ref_code = [ev.AA_CODE.get(a, -1) for a in ref]
    has_data, conserved = {}, {}
    for c in well:
        rows = M[labels == c]
        valid = rows >= 0
        n_valid = valid.sum(axis=0)
        matches = (valid & (rows == ref_code)).sum(axis=0)
        for i in range(len(ref)):
            has_data[c, i] = bool(n_valid[i] >= 3 and ref_code[i] >= 0)
            conserved[c, i] = bool(has_data[c, i]
                                   and matches[i] * 20 >= 17 * n_valid[i])
    return well, has_data, conserved


def spec_shortlist(ref, M, labels, exposure, min_cluster=None,
                   exposed_thresh=None):
    """Transcription of ShortlistOf(well) in EnvRobust.tla."""
    min_cluster = ev.MIN_CLUSTER if min_cluster is None else min_cluster
    exposed_thresh = (ev.env.EXPOSED_THRESH if exposed_thresh is None
                      else exposed_thresh)
    well, has_data, conserved = spec_cluster_inputs(ref, M, labels, min_cluster)
    out = set()
    for i in range(len(ref)):
        with_data = {c for c in well if has_data[c, i]}
        if not with_data:
            continue  # the spec's existential: no data never shortlists
        if exposure[i] >= exposed_thresh and all(
                conserved[c, i] for c in with_data):
            out.add(i)
    return out


def spec_stretches(cand, gap):
    """Transcription of Chain: connected components under |x - y| <= gap.

    Deliberately a graph traversal, not the sequential scan the code uses.
    """
    cand = sorted(cand)
    groups, seen = [], set()
    for i in cand:
        if i in seen:
            continue
        group, stack = {i}, [i]
        while stack:
            x = stack.pop()
            for y in cand:
                if y not in group and abs(x - y) <= gap:
                    group.add(y)
                    stack.append(y)
        seen |= group
        groups.append(sorted(group))
    return sorted(groups)


def random_residue_panel(rng, sizes=(8, 8, 8)):
    """Random Env-like panel: ref residues, a residue-code matrix and exposure."""
    length = rng.randint(4, 9)
    ref = "".join(rng.choice("ARNDCQEGHILKMFPSTWYVX") for _ in range(length))
    labels = np.repeat(np.arange(1, len(sizes) + 1), sizes)
    ref_code = np.array([ev.AA_CODE.get(a, -1) for a in ref])
    M = np.zeros((len(labels), length), dtype=np.int16)
    for c in range(len(sizes)):
        rows = np.flatnonzero(labels == c + 1)
        noise = rng.choice([0.05, 0.4])
        for j in range(length):
            for row in rows:
                r = rng.random()
                if r < noise:
                    M[row, j] = rng.choice([-1, -2])  # unaligned / unknown
                elif ref_code[j] >= 0 and rng.random() < 0.85:
                    M[row, j] = ref_code[j]
                else:
                    M[row, j] = rng.randrange(20)
    exposure = [rng.random() for _ in range(length)]
    return ref, M, labels, exposure


def test_env_robust_matches_spec():
    """cluster_robustness + thresholds + stretches equal the EnvRobust spec.

    At an exact boundary (identity == 0.85) float rounding decides the
    comparison, so boundary panels are skipped.
    """
    rng = random.Random(5)
    checked = 0
    for _ in range(150):
        ref, M, labels, exposure = random_residue_panel(rng)
        robust, _ = ev.cluster_robustness(ref, M, labels)
        if any(abs(r - ev.env.ROBUST_THRESH) <= 1e-9
               for r in robust if not np.isnan(r)):
            continue  # boundary: exact and float decisions may differ
        cand = {i for i in range(len(ref))
                if not np.isnan(robust[i])
                and robust[i] >= ev.env.ROBUST_THRESH
                and exposure[i] >= ev.env.EXPOSED_THRESH}
        assert cand == spec_shortlist(ref, M, labels, exposure)
        assert ev.group_stretches(sorted(cand)) == \
            spec_stretches(cand, ev.STRETCH_GAP)
        checked += 1
    assert checked >= 100, checked


def test_env_robust_spec_invariants_in_python():
    """I1, I2 and the stretch invariants I5-I9 re-checked on random panels."""
    rng = random.Random(11)
    for _ in range(60):
        ref, M, labels, exposure = random_residue_panel(rng)
        well, has_data, conserved = spec_cluster_inputs(
            ref, M, labels, ev.MIN_CLUSTER)
        cand = spec_shortlist(ref, M, labels, exposure)
        for i in cand:
            # I1: conserved in every well cluster that has data
            assert all(conserved[c, i] for c in well if has_data[c, i])
            # I2: data and exposure
            assert any(has_data[c, i] for c in well)
            assert exposure[i] >= ev.env.EXPOSED_THRESH
        groups = spec_stretches(cand, ev.STRETCH_GAP)
        # I5/I6: a partition of the candidates
        assert sorted(x for g in groups for x in g) == sorted(cand)
        assert len(groups) == len({tuple(g) for g in groups})
        for g, h in itertools.combinations(groups, 2):
            # I7: no edge across components
            assert all(abs(x - y) > ev.STRETCH_GAP for x in g for y in h)
            # I8: components are ordered intervals, never interleaved
            assert max(g) < min(h) or max(h) < min(g)
        # I9: consecutive members are at most GAP apart
        for g in groups:
            assert all(b - a <= ev.STRETCH_GAP for a, b in zip(g, g[1:]))


def test_env_robust_empty_well():
    """I4: no well-populated cluster gives an empty shortlist, not all-exposed."""
    ref, M, labels, exposure = random_residue_panel(
        random.Random(7), sizes=(3, 3))
    robust, n_clusters = ev.cluster_robustness(ref, M, labels)
    assert n_clusters == 0 and np.isnan(robust).all()
    assert spec_shortlist(ref, M, labels, exposure) == set()
    assert ev.group_stretches([]) == []


def test_env_robust_column_with_too_few_valid_rows():
    """A column with fewer than 3 valid rows is skipped like NaN."""
    ref = "AAAA"
    labels = np.array([1] * 8)
    M = np.zeros((8, 4), dtype=np.int16)
    M[:6, 0] = -1  # only 2 valid rows at position 0
    robust, _ = ev.cluster_robustness(ref, M, labels)
    assert np.isnan(robust[0]) and robust[1] == 1.0
    assert spec_shortlist(ref, M, labels, [1.0] * 4) == {1, 2, 3}


# ---------------------------------------------------------------- dms quartiles
def spec_quartile_labels(values, high):
    """Transcription of DmsQuartile.tla: quarter-integer quantile, inclusive.

    Kth is the k-th order statistic; num = quarter*(n-1) = 4k + r, so the
    quantile is (a1*(4-r) + a2*r)/4 and every comparison stays integral.
    """
    present = sorted(v for v in values if not np.isnan(v))
    n = len(present)
    if n == 0:
        return [float("nan")] * len(values)
    num = (3 if high else 1) * (n - 1)
    k, r = divmod(num, 4)
    a1 = present[k]
    a2 = present[min(k + 1, n - 1)]
    qnum = 4 * a1 if r == 0 else a1 * (4 - r) + a2 * r
    out = []
    for v in values:
        if np.isnan(v):
            out.append(float("nan"))
        elif high:
            out.append(1.0 if 4 * v >= qnum else 0.0)
        else:
            out.append(1.0 if 4 * v <= qnum else 0.0)
    return out


def test_dms_quartile_labels_match_spec():
    """dms_validation.labels_quartile equals the DmsQuartile spec operators.

    Integer values keep every quantile a quarter-integer, exactly
    representable, so no comparison is decided by float rounding.
    """
    rng = random.Random(13)
    for _ in range(200):
        n = rng.randint(0, 12)
        values = [float("nan") if rng.random() < 0.2 else float(rng.randint(0, 20))
                  for _ in range(n)]
        series = pd.Series(values, dtype=float)
        for high in (True, False):
            got = dv.labels_quartile(series, high).to_numpy(dtype=float)
            want = np.array(spec_quartile_labels(values, high))
            assert np.array_equal(np.isnan(got), np.isnan(want))
            assert np.array_equal(got[~np.isnan(got)], want[~np.isnan(want)])


def test_dms_quartile_spec_invariants_in_python():
    """I1-I4 re-checked on random panels (TLC checks them on the fixed ones)."""
    rng = random.Random(17)
    for _ in range(100):
        n = rng.randint(1, 10)
        values = [float(rng.randint(0, 8)) for _ in range(n)]
        high = spec_quartile_labels(values, True)
        low = spec_quartile_labels(values, False)
        for i in range(n):
            for j in range(n):
                if high[i] == 1.0 and values[i] <= values[j]:
                    assert high[j] == 1.0   # I1: upper set
                if low[i] == 1.0 and values[j] <= values[i]:
                    assert low[j] == 1.0    # I2: lower set
        assert 4 * sum(high) >= n           # I3: at least a quarter
        if len(set(values)) == 1:           # I4: constant data labels everything
            assert all(h == 1.0 for h in high) and all(l == 1.0 for l in low)


# ---------------------------------------------------------------- env map
HAS_ENV_DATA = (ROOT / "data" / "env_sequences.fasta").exists() \
    and (ROOT / "data" / "hxb2" / "hxb2_cds_aa.fasta").exists()


def spec_pairs(columns, ref_len, query_len):
    """Transcription of EnvMap.tla's I3: positions counted from the prefix.

    Deliberately the naive O(n^2) count, not the running counters the code uses.
    """
    out = set()
    for j in range(1, len(columns) + 1):
        rc, qc = columns[j - 1]
        if rc == "-" or qc == "-":
            continue
        r = sum(c[0] != "-" for c in columns[:j]) - 1
        q = sum(c[1] != "-" for c in columns[:j]) - 1
        assert 0 <= r < ref_len and 0 <= q < query_len
        out.add((r, q))
    return out


def test_env_map_matches_spec():
    """align.aligned_pairs equals the spec's prefix-count definition of the pairs."""
    aligner = align.make_aligner()
    rng = random.Random(19)
    for _ in range(60):
        ref = "".join(rng.choice("ARNDCQEGHILKMFPSTWYV")
                      for _ in range(rng.randint(3, 15)))
        query = "".join(rng.choice("ARNDCQEGHILKMFPSTWYVXB?")
                        for _ in range(rng.randint(1, 14)))
        sanitized = align.sanitize(query)
        aln = aligner.align(ref, sanitized)[0]
        columns = list(zip(aln[0], aln[1]))
        actual = {(rp, qp) for rp, qp, _, _ in
                  align.aligned_pairs(aligner, ref, sanitized)}
        assert actual == spec_pairs(columns, len(ref), len(sanitized))
        # I2: strictly order-preserving (TLC checks it on the panel)
        pairs = sorted(actual)
        assert all(r1 < r2 and q1 < q2
                   for (r1, q1), (r2, q2) in zip(pairs, pairs[1:]))


@pytest.mark.skipif(not HAS_ENV_DATA, reason="cached Env data not present")
def test_env_map_invariants_on_cached_env():
    """I1, I2 and I5 on every cached Env sequence mapped onto HXB2."""
    seqs = [s for _, s in io.read_fasta(str(ROOT / "data" / "env_sequences.fasta"))]
    ref = next(s for rid, s in io.read_fasta(
        str(ROOT / "data" / "hxb2" / "hxb2_cds_aa.fasta")) if "NP_057856.1" in rid)
    aligner = align.make_aligner()
    for seq in seqs:
        positions = sorted(align.map_to_reference(aligner, ref, seq))
        assert positions and all(0 <= p < len(ref) for p in positions)  # I1
        pairs = sorted((rp, qp) for rp, qp, _, _ in
                       align.aligned_pairs(aligner, ref, align.sanitize(seq)))
        assert len({r for r, _ in pairs}) == len(pairs)                  # I5
        assert all(r1 < r2 and q1 < q2
                   for (r1, q1), (r2, q2) in zip(pairs, pairs[1:]))       # I2


# ---------------------------------------------------------------- cigar walk
QUERY_OPS = set("MI=X")


def spec_ops(cigar):
    """Transcription of CigarWalk.tla's op sequence from a CIGAR string.

    A token is a digit run followed by one op letter; anything else resets the
    digits, so malformed text is not an op.
    """
    ops, digits = [], ""
    for ch in cigar:
        if ch.isdigit():
            digits += ch
        elif ch in "MIDNSHP=X" and digits:
            ops.append((int(digits), ch))
            digits = ""
        else:
            digits = ""
    return ops


def spec_query_total(cigar):
    """Transcription of QuerySum(Len(Ops))."""
    return sum(n for n, op in spec_ops(cigar) if op in QUERY_OPS)


def test_cigar_walk_matches_spec():
    """aligned_query_length equals the spec's prefix-sum total."""
    from src import hiv_fusion_detect as hfd
    rng = random.Random(23)
    for _ in range(300):
        cigar = "".join(str(rng.randint(0, 30)) + rng.choice("MIDNSHP=X")
                        for _ in range(rng.randint(0, 6)))
        assert hfd.aligned_query_length(cigar) == spec_query_total(cigar)
    # adversarial: junk between tokens, trailing digits, lowercase, empty
    for cigar in ("", "10Z5M", "M10", "5M5", "0M", "10m5M", "5M2D3N"):
        assert hfd.aligned_query_length(cigar) == spec_query_total(cigar)


SAM_DIR = os.environ.get("HIV_SAM_DIR", "/media/nfs_op/backup/dclavijo/hiv_real_data")
SAM_FILES = sorted(glob.glob(os.path.join(SAM_DIR, "*hivlocal.sam")))


@pytest.mark.skipif(not SAM_FILES, reason="real SAM data not mounted")
def test_cigar_sam_accounting_on_real_data():
    """I4 on real SAMs: aligned query + soft clips == len(SEQ), and <= it."""
    checked = 0
    for path in SAM_FILES:
        for line in open(path):
            if line.startswith("@"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 11 or fields[9] == "*":
                continue
            ops = spec_ops(fields[5])
            aligned = sum(n for n, op in ops if op in QUERY_OPS)
            soft = sum(n for n, op in ops if op == "S")
            assert aligned + soft == len(fields[9]), (path, fields[0], fields[5])
            assert aligned <= len(fields[9])
            checked += 1
    assert checked > 0


# ---------------------------------------------------------------- fair universe
def spec_label_set(contacts0):
    """Transcription of FairUniverse.tla's LabelSet: the +1 image."""
    return {c + 1 for c in contacts0}


def spec_universe(pos, has_exposure, has_robust):
    """Transcription of UniverseOf: positions measured for both."""
    return {p for p in pos if p in has_exposure and p in has_robust}


def test_contact_labels_match_spec():
    """is_contact equals the spec's +1 label image restricted to positions."""
    from src import validate_epitopes as vep
    rng = random.Random(31)
    for _ in range(100):
        contacts = set(rng.sample(range(0, 20), rng.randint(0, 6)))
        pos = set(range(1, rng.randint(1, 25)))
        got = {p for p in pos if vep.is_contact(p, contacts)}
        assert got == spec_label_set(contacts) & pos


def test_fair_universe_matches_spec_transcription(tmp_path, monkeypatch):
    """env.load_fair_universe equals the spec's intersection transcription."""
    import pandas as pd
    rng = random.Random(37)
    monkeypatch.setattr(paths, "OUT", str(tmp_path))
    for _ in range(50):
        n = rng.randint(1, 15)
        df = pd.DataFrame({
            "hxb2_pos": list(range(1, n + 1)),
            "rel_sasa": [rng.choice([float("nan"), rng.random()]) for _ in range(n)],
            "cluster_robustness": [rng.choice([float("nan"), rng.random()]) for _ in range(n)],
        })
        df.to_csv(tmp_path / "env_vulnerability.csv", index=False)
        pos = set(df["hxb2_pos"])
        exposure = {p for p, v in zip(df["hxb2_pos"], df["rel_sasa"]) if not np.isnan(v)}
        robust = {p for p, v in zip(df["hxb2_pos"], df["cluster_robustness"]) if not np.isnan(v)}
        got = set(env.load_fair_universe()["hxb2_pos"])
        assert got == spec_universe(pos, exposure, robust)


# ---------------------------------------------------------------- design orthogonality
def spec_dot(D, f, g):
    """Transcription of DesignOrth.tla's Dot over a design matrix."""
    return sum(D[r][f] * D[r][g] for r in range(len(D)))


def spec_effect(D, f, y):
    """Transcription of DesignOrth.tla's Eff over a response vector."""
    return sum(D[r][f] * y[r] for r in range(len(D)))


def spec_colsum(D, f):
    """Transcription of I1: the signed column sum (intercept dot product)."""
    return sum(D[r][f] for r in range(len(D)))


def test_hadamard_design_matches_spec():
    """hadamard columns are balanced and orthogonal; recovery is exact."""
    from src.lib import design
    for order in (2, 4, 8, 16):
        H = design.hadamard(order)
        D = [[int(H[r][f]) for f in range(1, order)] for r in range(order)]
        for f in range(order - 1):
            assert spec_colsum(D, f) == 0                     # I1 balance
            assert spec_dot(D, f, f) == order                 # unit norm
            for g in range(order - 1):
                if f != g:
                    assert spec_dot(D, f, g) == 0             # I2 orthogonal
        for i in range(order - 1):
            y = [D[r][i] for r in range(order)]
            for j in range(order - 1):
                # I3: recovered on its own factor, invisible elsewhere
                assert spec_effect(D, j, y) == (order if i == j else 0)


def test_screen_recovers_main_effect():
    """design.screen returns the high-low difference of a pure main effect."""
    from src.lib import design
    factors = {"a": (1.0, 3.0), "b": (2.0, 6.0), "c": (0.5, 2.0)}
    effects = dict(design.screen(factors, lambda cfg: cfg["a"], fold=True))
    assert effects["a"] == pytest.approx(2.0)  # high - low
    assert effects["b"] == pytest.approx(0.0, abs=1e-12)
    assert effects["c"] == pytest.approx(0.0, abs=1e-12)
# ---------------------------------------------------------------- epitope contacts
def spec_epitope_sets(chains, env, molecules):
    """Hand transcription of EpitopeContacts.tla's Env and Partners sets.

    ``chains`` maps chain id -> sequence, ``env`` is the set the alignment test
    accepted, ``molecules`` the COMPND names that exist. Deliberately written
    as set comprehensions, not the code's list loop.
    """
    antibody = {c for c in chains
                if c in molecules and structure.is_antibody_chain(molecules[c])}
    env_set = {c for c in chains if c not in antibody and c in env}
    partners = {c for c in chains
                if c not in env_set
                and len(chains[c]) >= structure.MIN_PARTNER_LEN
                and (c in antibody or c not in molecules)}
    return env_set, partners


def test_epitope_partners_match_spec():
    rng = random.Random(23)
    names = ["Fab heavy chain", "CD4 receptor", "nanobody", "gp120",
             "single-chain Fv"]
    for _ in range(200):
        ids = [f"c{i}" for i in range(rng.randint(0, 6))]
        chains = {c: ("A" * rng.randint(10, 60), []) for c in ids}
        molecules = {c: rng.choice(names) for c in ids if rng.random() < 0.7}
        # env_chains() already excludes antibody chains; feeding a raw env
        # set that contains one would break that precondition
        env = {c: {} for c in ids
               if rng.random() < 0.4
               and not (c in molecules
                        and structure.is_antibody_chain(molecules[c]))}
        env_set, want = spec_epitope_sets({c: chains[c][0] for c in ids},
                                         env, molecules)
        got = set(structure.antibody_partners(chains, env, molecules))
        assert got == want
        assert not (got & env_set)                                     # I1
        assert all(c not in molecules
                   or not structure.is_antibody_chain(molecules[c])
                   for c in env_set)                                   # I2


def test_epitope_env_veto_matches_spec():
    # a chain annotated as antibody is vetoed before the alignment test (I2)
    seq = "ACDEFGHIKLMNPQRSTVWY" * 8
    chains = {"A": (seq, []), "B": (seq, [])}
    assert set(structure.env_chains(chains, seq, {"B": "Fab heavy chain"})) == {"A"}
    assert set(structure.env_chains(chains, seq, {})) == {"A", "B"}


def test_epitope_antibody_predicate():
    assert structure.is_antibody_chain("Fab heavy chain")
    assert structure.is_antibody_chain("Nanobody")
    assert not structure.is_antibody_chain("CD4 receptor")
    assert not structure.is_antibody_chain("")
