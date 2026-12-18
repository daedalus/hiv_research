"""Exact combinatorial algorithms: hitting sets, orbits, automaton counts, NTT.

Everything here is exact integer or rational arithmetic. Where a closed-form
generating function exists (Goulden-Jackson clusters, Burnside orbits) the
code evaluates the same quantity by an equivalent finite algorithm, and the
tests pin both against brute-force enumeration and OEIS sequences
(A000045, A000073, A007318).
"""
from __future__ import annotations

import itertools
from fractions import Fraction


def _minimise(sets: list[frozenset]) -> list[frozenset]:
    """Drop every set that is a superset of another; stable, deterministic order."""
    kept: list[frozenset] = []
    for s in sorted(sets, key=lambda t: (len(t), sorted(t))):
        if not any(t <= s for t in kept):
            kept.append(s)
    return kept


def _bounded_minimal_hitting_sets(edges: list[frozenset], max_size: int) -> list[frozenset]:
    """All minimal hitting sets of size <= max_size by binary branching.

    Complete and duplicate-free: at each node take the smallest element x of
    the smallest uncovered edge and decide x in or x out. An excluded element
    never returns, so every set is generated once. Unlike a size-capped Berge
    pass this is output-sensitive on large sparse hypergraphs (Berge keeps
    millions of partial transversals that the cap cannot prune).
    """
    found: list[frozenset] = []

    def search(chosen: frozenset, excluded: frozenset) -> None:
        uncovered = [e for e in edges if not chosen & e]
        if not uncovered:
            found.append(chosen)
            return
        if len(chosen) >= max_size:
            return
        edge = min(uncovered, key=lambda e: len(e - excluded))
        options = sorted(edge - excluded)
        if not options:
            return  # this edge can no longer be hit
        x = options[0]
        search(chosen | {x}, excluded)      # x in
        search(chosen, excluded | {x})      # x out

    search(frozenset(), frozenset())
    # a pick can become redundant after a later one, so filter non-minimal
    return _minimise(found)


def minimal_transversals(edges, max_size: int | None = None) -> list[frozenset]:
    """All minimal hitting sets of a hypergraph.

    A transversal meets every edge; it is minimal when no proper subset does.
    The empty hypergraph has the single transversal set() and an empty edge
    makes the hypergraph unhittable (no transversals).

    Without ``max_size`` this is Berge's algorithm: duplicate edges are
    deduplicated and supersets pruned after each edge, keeping only the
    minimal partial transversals - every minimal transversal extends one.
    With ``max_size`` a binary-branching DFS enumerates only transversals up
    to that size (Berge's intermediate partials grow to C(elements, max_size)
    on large sparse hypergraphs, so the cap alone does not bound it).

    Worst case is exponential in the number of edges (the output itself can
    be); fine for the small panels this is used on.
    """
    if max_size is not None and max_size < 1:
        raise ValueError("max_size must be positive")
    edges = [frozenset(e) for e in edges]
    if any(not e for e in edges):
        return []
    if max_size is not None:
        return _bounded_minimal_hitting_sets(list(dict.fromkeys(edges)), max_size)

    transversals = [frozenset()]
    for edge in dict.fromkeys(edges):
        grown = []
        for t in transversals:
            if t & edge:
                grown.append(t)
            else:
                grown.extend(t | {x} for x in edge)
        transversals = _minimise(grown)
    return transversals


def minimum_hitting_set(edges) -> frozenset:
    """A smallest hitting set (ties broken by sorted element order).

    Depth-first branch and bound: pick the smallest uncovered edge, branch on
    which of its elements joins the set, and prune when the current set cannot
    be strictly smaller than the best found. Exact, exponential worst case.
    """
    edges = [frozenset(e) for e in edges]
    if any(not e for e in edges):
        raise ValueError("an empty edge cannot be hit")
    edges = list(dict.fromkeys(edges))
    best: list[frozenset | None] = [None]

    def search(chosen: frozenset) -> None:
        if all(chosen & e for e in edges):
            if best[0] is None or len(chosen) < len(best[0]):
                best[0] = chosen
            return
        if best[0] is not None and len(chosen) + 1 >= len(best[0]):
            return  # one more element at least; cannot beat the best
        edge = min((e for e in edges if not chosen & e), key=len)
        for x in sorted(edge):
            search(chosen | {x})

    search(frozenset())
    return best[0]  # type: ignore[return-value]


def orbit_subset_count(multiplicities, k: int) -> int:
    """k-subsets up to permutation within classes (Burnside / Polya).

    Choosing j_c items from class c gives one orbit per vector j with
    0 <= j_c <= n_c and sum j = k, so the count is the coefficient of x^k in
    prod_c (1 + x + ... + x^{n_c}) - a multiset count, not C(total, k).
    """
    if k < 0:
        return 0
    counts = [1]
    for m in multiplicities:
        new = [0] * (len(counts) + m)
        for i, c in enumerate(counts):
            for j in range(m + 1):
                new[i + j] += c
        counts = new
    return counts[k] if k < len(counts) else 0


# ------------------------------------------------- weighted automaton counts
def _goto(children, fail, node: int, ch) -> int:
    """Aho-Corasick transition: follow failure links until a child exists."""
    while node and ch not in children[node]:
        node = fail[node]
    return children[node].get(ch, 0)


def _build_automaton(motifs, alphabet) -> tuple[list[dict], list[int], list[bool]]:
    """Trie + failure links; terminal is closed under the failure links."""
    children: list[dict] = [{}]
    terminal = [False]
    for motif in motifs:
        node = 0
        for ch in motif:
            if ch not in alphabet:
                raise ValueError(f"motif {motif!r} uses {ch!r}, missing from weights")
            if ch not in children[node]:
                children.append({})
                terminal.append(False)
                children[node][ch] = len(children) - 1
            node = children[node][ch]
        terminal[node] = True

    fail = [0] * len(children)
    queue = [0]
    for node in queue:  # BFS: fail links of the parent are set before the child
        for ch, child in children[node].items():
            fail[child] = _goto(children, fail, fail[node], ch) if node else 0
            terminal[child] = terminal[child] or terminal[fail[child]]
            queue.append(child)
    return children, fail, terminal


def avoid_counts(motifs, n: int, weights):
    """Exact weighted count of length-n words avoiding every motif.

    This is the Goulden-Jackson quantity F(z) - the generating function of
    words with no bad word as a factor - coefficient [z^n], with letter
    weights. The equivalent Aho-Corasick transfer matrix is used instead of
    the cluster recursion: same exact counts, overlaps handled by the failure
    links, no risk of double-counting marks.

    Args:
        motifs: bad words over the same alphabet as weights (non-empty).
        n: word length (n >= 0).
        weights: letter -> non-negative int or Fraction (not all zero).
    Returns:
        Total weight of avoiding words, in the weights' arithmetic domain
        (int when all weights are ints, Fraction once a fraction enters).
    """
    if n < 0:
        raise ValueError("n must be non-negative")
    weights = dict(weights)
    if not weights or any(w < 0 for w in weights.values()) or sum(weights.values()) <= 0:
        raise ValueError("weights must be non-negative and not all zero")
    if any(not m for m in motifs):
        raise ValueError("motifs must be non-empty")
    children, fail, terminal = _build_automaton(motifs, weights)

    dp = [0] * len(children)
    dp[0] = 1
    for _ in range(n):
        nxt = [0] * len(children)
        for state, mass in enumerate(dp):
            if not mass:
                continue
            for ch, w in weights.items():
                to = _goto(children, fail, state, ch)
                if not terminal[to]:
                    nxt[to] += mass * w
        dp = nxt
    return sum(dp)


def longest_run_distribution(n: int, p, max_run: int) -> list[Fraction]:
    """Exact distribution of the longest run of hits in n weighted trials.

    Each trial is a hit (weight p) or a miss (weight 1 - p). Returns a list of
    length max_run + 1: entry r < max_run is P(longest run == r) and entry
    max_run is P(longest run >= max_run). Avoiding k consecutive hits is
    avoid_counts, so consecutive avoidances difference into the masses.
    """
    p = Fraction(p)
    if not 0 < p <= 1:
        raise ValueError("p must be in (0, 1]")
    if max_run < 1:
        raise ValueError("max_run must be positive")
    weights = {"M": p, "X": 1 - p}

    def no_run(k: int) -> Fraction | int:
        return Fraction(0) if k <= 0 else avoid_counts(["M" * k], n, weights)

    # P(longest < k) = P(no run of k); the tail closes the distribution
    masses = [no_run(1)]
    for k in range(2, max_run + 1):
        masses.append(no_run(k) - no_run(k - 1))
    return masses + [1 - no_run(max_run)]


# --------------------------------------------------- number-theoretic transform
# 998244353 = 119 * 2^23 + 1 is prime with primitive root 3, so a length up to
# 2^23 power-of-two transform exists exactly - no floating point anywhere.
NTT_MOD = 998244353
NTT_ROOT = 3
_NTT_MAX_SIZE = 1 << 23


def _ntt(a: list[int], invert: bool) -> None:
    """In-place iterative Cooley-Tukey NTT (bit reversal, then butterflies)."""
    n = len(a)
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j |= bit
        if i < j:
            a[i], a[j] = a[j], a[i]

    length = 2
    while length <= n:
        root = pow(NTT_ROOT, (NTT_MOD - 1) // length, NTT_MOD)
        if invert:
            root = pow(root, NTT_MOD - 2, NTT_MOD)
        for start in range(0, n, length):
            w = 1
            half = length // 2
            for i in range(start, start + half):
                u, v = a[i], a[i + half] * w % NTT_MOD
                a[i], a[i + half] = (u + v) % NTT_MOD, (u - v) % NTT_MOD
                w = w * root % NTT_MOD
        length <<= 1

    if invert:
        n_inv = pow(n, NTT_MOD - 2, NTT_MOD)
        for i in range(n):
            a[i] = a[i] * n_inv % NTT_MOD


def ntt_convolution(a, b, mod: int = NTT_MOD) -> list[int]:
    """Exact convolution of integer sequences modulo mod (number-theoretic transform).

    Unlike a float FFT every coefficient is an exact integer residue, never a
    rounded float - use it when coefficients approach 2^53 or the application
    needs exact residues (e.g. wildcard string matching by convolution).
    Coefficients must already be residues in [0, mod).
    """
    a, b = list(a), list(b)
    if not a or not b:
        return []
    if any(x != x % mod for x in a + b):
        raise ValueError(f"coefficients must be residues in [0, {mod})")
    size = 1
    while size < len(a) + len(b) - 1:
        size <<= 1
    if size > _NTT_MAX_SIZE:
        raise ValueError(f"input too long for a {_NTT_MAX_SIZE}-point transform")

    fa = a + [0] * (size - len(a))
    fb = b + [0] * (size - len(b))
    _ntt(fa, invert=False)
    _ntt(fb, invert=False)
    for i in range(size):
        fa[i] = fa[i] * fb[i] % mod
    _ntt(fa, invert=True)
    return fa[: len(a) + len(b) - 1]
