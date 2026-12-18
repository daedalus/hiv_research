"""Design of experiments: orthogonal screening, covering arrays, Halton points.

Screening k knobs with a full grid costs 2^k runs. A Plackett-Burman design
uses the k+1 columns of a Hadamard matrix: one run per row, each factor at its
low or high level, and every main effect estimated from the same few runs::

    H(order) rows = runs, columns 1..k = factors, column 0 = intercept
    effect_j = (1 / runs) * sum_i H[i, j] * y_i

Main effects are aliased with two-factor interactions in the half design;
``fold=True`` runs the negated design too (2 * order runs) and cancels that
aliasing (resolution IV). Screening only: it says which knobs matter, not
where their optimum is.

``covering_array`` is the multi-level extension: every ``strength``-tuple of
columns sees every level combination at least once, so pairwise interactions
are exercised without the full grid. ``halton`` gives deterministic
low-discrepancy points (pairwise-coprime prime bases) for integrating or
sweeping a parameter box when random Monte Carlo is too noisy.

Hadamard orders supported: powers of two (Sylvester) and q+1 for prime
q = 3 mod 4 (Paley I), plus doublings of any supported order.
"""
from __future__ import annotations

import itertools
from collections.abc import Callable, Mapping, Sequence

import numpy as np


def _is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def _sylvester(order: int) -> np.ndarray:
    H = np.ones((1, 1), dtype=int)
    while H.shape[0] < order:
        H = np.block([[H, H], [H, -H]])
    return H


def _paley(q: int) -> np.ndarray:
    """Paley I: [[1, 1^T], [1, Q - I]] with Q[i, j] = chi(i - j) mod q."""
    residues = {a * a % q for a in range(1, q)}
    chi = np.array([0 if a == 0 else (1 if a % q in residues else -1)
                    for a in range(q)])
    Q = chi[(np.arange(q)[:, None] - np.arange(q)[None, :]) % q]
    return np.block([[np.ones((1, 1), dtype=int), np.ones((1, q), dtype=int)],
                     [np.ones((q, 1), dtype=int), Q - np.eye(q, dtype=int)]])


def hadamard(order: int) -> np.ndarray:
    """Hadamard matrix of *order* (rows are orthogonal, entries +-1).

    Raises ValueError for an order with no construction here (e.g. 28).
    """
    if order < 1:
        raise ValueError(f"order must be positive, got {order}")
    if order == 1:
        return np.ones((1, 1), dtype=int)
    if order & (order - 1) == 0:  # power of two
        return _sylvester(order)
    if _is_prime(order - 1) and (order - 1) % 4 == 3:  # Paley I
        return _paley(order - 1)
    if order % 2 == 0:  # doubling: H(2n) = H(2) (x) H(n)
        try:
            return np.kron(np.array([[1, 1], [1, -1]]), hadamard(order // 2))
        except ValueError:
            pass
    raise ValueError(f"no Hadamard construction for order {order}")


def _smallest_order(need: int) -> int:
    """Smallest supported Hadamard order with at least *need* columns."""
    order = 1
    while True:
        try:
            H = hadamard(order)
        except ValueError:
            H = None
        if H is not None and H.shape[1] >= need:
            return order
        order += 1


def screen(factors: Mapping[str, tuple[float, float]],
           run: Callable[[dict[str, float]], float],
           fold: bool = False) -> list[tuple[str, float]]:
    """Rank factor main effects on ``run(config) -> response``.

    Args:
        factors: name -> (low, high) level.
        run: evaluates one configuration; must be deterministic for the
            ranking to mean anything.
        fold: also run the negated design, cancelling 2-factor aliasing at
            twice the cost.

    Returns:
        [(name, effect)] sorted by |effect| descending. The effect is the
        high-minus-low difference in the response, in response units.
    """
    names = list(factors)
    H = hadamard(_smallest_order(len(names) + 1))[:, 1:len(names) + 1]

    def evaluate(row: np.ndarray) -> float:
        cfg = {name: hi if level > 0 else lo
               for name, level, (lo, hi) in zip(names, row, factors.values())}
        return float(run(cfg))

    effects = np.zeros(len(names))
    for row in H:
        effects += row * evaluate(row)
        if fold:
            effects -= row * evaluate(-row)
    # (1/runs) sum H y is the coded coefficient; x2 gives the high-low difference
    effects *= 2.0 / (len(H) * (2 if fold else 1))

    return sorted(zip(names, effects.tolist()), key=lambda kv: abs(kv[1]), reverse=True)


def _primes(count: int) -> list[int]:
    """First ``count`` primes (trial division against the primes already found)."""
    out: list[int] = []
    candidate = 2
    while len(out) < count:
        if all(candidate % p for p in out if p * p <= candidate):
            out.append(candidate)
        candidate += 1
    return out


def radical_inverse(index: int, base: int) -> float:
    """van der Corput radical inverse: the digits of index in base, reflected.

    Example: radical_inverse(3, 2) == 0.75  (11_2 -> 0.11_2)
    """
    if index < 0 or base < 2:
        raise ValueError("index must be non-negative and base >= 2")
    value, factor = 0.0, 1.0 / base
    i = index
    while i:
        value += (i % base) * factor
        i //= base
        factor /= base
    return value


def halton(n: int, dim: int, bases: Sequence[int] | None = None) -> np.ndarray:
    """First ``n`` points of the Halton sequence in ``dim`` dimensions.

    Dimension d uses base b_d with the bases pairwise coprime (the first
    primes by default): that coprimality is what makes the sequence
    low-discrepancy, the number-theoretic alternative to random Monte Carlo
    for integrating over a parameter box.

    Returns an (n, dim) array with values in [0, 1).
    """
    if n <= 0 or dim <= 0:
        raise ValueError("n and dim must be positive")
    bases = _primes(dim) if bases is None else list(bases)
    if len(bases) != dim:
        raise ValueError("bases must give one base per dimension")
    if any(b < 2 for b in bases):
        raise ValueError("bases must be >= 2")
    return np.array([[radical_inverse(i, b) for b in bases]
                     for i in range(1, n + 1)])


def _tuple_covered(spec: tuple[tuple[int, ...], tuple[int, ...]],
                   row: Sequence[int]) -> bool:
    cols, levels = spec
    return all(row[c] == v for c, v in zip(cols, levels))


def _tuple_specs(levels: list[int], strength: int) -> list[tuple[tuple[int, ...], tuple[int, ...]]]:
    """Every (columns, levels) tuple that a covering array must cover once."""
    specs = []
    for cols in itertools.combinations(range(len(levels)), strength):
        specs.extend((cols, lv) for lv in
                     itertools.product(*(range(levels[c]) for c in cols)))
    return specs


def _best_level(c: int, n_levels: int, specs, uncovered, row: list[int]) -> int:
    """Level of column c covering the most uncovered tuples, given fixed row."""
    best_v, best_gain = 0, -1
    for v in range(n_levels):
        row[c] = v
        gain = sum(1 for t in uncovered if _tuple_covered(specs[t], row))
        if gain > best_gain:
            best_v, best_gain = v, gain
    row[c] = -1
    return best_v


def covering_array(levels: Sequence[int], strength: int) -> np.ndarray:
    """A covering array CA(N; strength, k, levels) by greedy row construction.

    For every set of ``strength`` columns, every combination of their levels
    appears in at least one row. Strength 2 exercises every two-factor
    interaction of a parameter sweep with far fewer runs than the full grid.
    Nothing is random, so the array is reproducible.

    Args:
        levels: per-column number of levels (each >= 1).
        strength: tuple size to cover (1 <= strength <= len(levels)).
    Returns:
        (N, k) int array. Greedy is a certified upper bound, not a minimal
        covering array; the consumer should verify tuple coverage it relies on.
    """
    levels = [int(m) for m in levels]
    if not levels or not 1 <= strength <= len(levels):
        raise ValueError("need 1 <= strength <= number of columns")
    if any(m < 1 for m in levels):
        raise ValueError("every column needs at least one level")
    k = len(levels)

    # strength 1: one row per level of the widest column is optimal
    if strength == 1:
        return np.array([[min(r, m - 1) for m in levels]
                         for r in range(max(levels))])

    specs = _tuple_specs(levels, strength)
    uncovered = set(range(len(specs)))
    rows = []
    while uncovered:
        row = [-1] * k
        cols, lv = specs[min(uncovered)]
        for c, v in zip(cols, lv):
            row[c] = v
        # extend the row column by column, each time keeping the level that
        # covers the most still-uncovered tuples given the levels already fixed
        for c in range(k):
            if row[c] < 0:
                row[c] = _best_level(c, levels[c], specs, uncovered, row)
        rows.append(row)
        uncovered = {t for t in uncovered if not _tuple_covered(specs[t], row)}
    return np.array(rows, dtype=int)
