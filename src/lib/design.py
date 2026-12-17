"""Two-level orthogonal screening designs (Plackett-Burman over Hadamard).

Screening k knobs with a full grid costs 2^k runs. A Plackett-Burman design
uses the k+1 columns of a Hadamard matrix: one run per row, each factor at its
low or high level, and every main effect estimated from the same few runs::

    H(order) rows = runs, columns 1..k = factors, column 0 = intercept
    effect_j = (1 / runs) * sum_i H[i, j] * y_i

Main effects are aliased with two-factor interactions in the half design;
``fold=True`` runs the negated design too (2 * order runs) and cancels that
aliasing (resolution IV). Screening only: it says which knobs matter, not
where their optimum is.

Hadamard orders supported: powers of two (Sylvester) and q+1 for prime
q = 3 mod 4 (Paley I), plus doublings of any supported order.
"""
from __future__ import annotations

from collections.abc import Callable, Mapping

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
