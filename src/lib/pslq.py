"""PSLQ integer-relation detection over arbitrary-precision decimals.

Question: given values x_1..x_n known to some precision, is there a
nontrivial integer vector a with a_1 x_1 + ... + a_n x_n = 0? PSLQ
(Ferguson & Bailey 1992; Ferguson, Bailey & Arno 1999) searches for one with
all coefficients below ``max_coeff`` and, when it reports nothing, the norm
bound from the paper proves that no relation below that bound exists.

Model: the algorithm keeps a unimodular integer matrix B and a
lower-triangular H with y = B x / ||x||. A column i of B whose y entry drops
below the tolerance is a candidate; it is accepted only if every
coefficient is below ``max_coeff``. The relation is exact for the Decimal
values passed in - always verify the residual - and a relation among
approximations of constants is only as good as their precision: a PSLQ hit
is a hypothesis, never a result.

Arithmetic is the stdlib ``decimal`` at ``prec`` digits, with exact Python
ints for B; no new dependency. The first element of a relation can be read as
"sum a_i x_i ~ 0" in units of the normalized vector (|y| <= 1), so the
tolerance is relative to ||x||.

Usage:
    from decimal import Decimal
    from src.lib.pslq import pslq
    pslq([Decimal(2).ln(), Decimal(3).ln(), Decimal(6).ln()], max_coeff=10)
Outputs:
    PslqResult(relation, certified, steps, residual)
"""
from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal, ROUND_HALF_EVEN, localcontext
from fractions import Fraction

DEFAULT_PREC = 60        # decimal digits of working precision
DEFAULT_MAX_COEFF = 1000
DEFAULT_MAX_STEPS = 100
MIN_PREC = 20            # below this the algorithm is meaningless
GUARD_DIGITS = 2         # default tolerance max_coeff * 10^(GUARD_DIGITS - prec)
NORM_SAFETY = 100        # divisor in the paper's norm lower bound


@dataclass(frozen=True)
class PslqResult:
    """Outcome of one PSLQ run.

    relation: primitive integer relation (a column of a unimodular matrix),
        or None when none below ``max_coeff`` was found.
    certified: True when the run ended on the norm bound - no relation with
        all coefficients below ``max_coeff`` can exist at this precision;
        False when the step budget ran out first.
    steps: iterations performed.
    residual: |sum a_i x_i| for the returned relation, None otherwise.
    """
    relation: tuple[int, ...] | None
    certified: bool
    steps: int
    residual: Decimal | None


def _to_decimal(value) -> Decimal:
    """Decimal for one input; exact for int/Decimal/str, rounded otherwise.

    A Fraction is divided in the current context, and a float goes through
    its shortest round-trip repr (so 0.1 means the decimal 0.1, not the
    binary expansion).
    """
    if isinstance(value, Decimal):
        return value
    if isinstance(value, int):
        return Decimal(value)
    if isinstance(value, Fraction):
        return Decimal(value.numerator) / Decimal(value.denominator)
    if isinstance(value, float):
        return Decimal(repr(value))
    if isinstance(value, str):
        return Decimal(value)
    raise TypeError(f"cannot treat {type(value).__name__} as a real number")


def _nearest_integer(num: Decimal, den: Decimal) -> int:
    """Nearest integer to num/den (0 when the quotient is undefined)."""
    if den == 0:
        return 0
    return int((num / den).to_integral_value(rounding=ROUND_HALF_EVEN))


def _hermite_reduce(H, B, y, i: int, j: int) -> None:
    """One PSLQ row reduction of row i against row j.

    H[i] -= q H[j] (columns <= j), y[j] += q y[i], and B keeps y = B x:
    column j of B gains q times column i. The paper's inverse matrix A is
    never read, so it is not maintained.
    """
    q = _nearest_integer(H[i][j], H[j][j])
    if q == 0:
        return
    y[j] += q * y[i]
    for k in range(j + 1):
        H[i][k] -= q * H[j][k]
    for k in range(len(B)):
        B[k][j] += q * B[k][i]


def _select_index(H, n: int) -> int:
    """argmax of the PSLQ gamma criterion over rows 0..n-2.

    The paper picks m maximising g^i |H[i][i]| with g = 2/sqrt(3). Its
    square (4/3)^i H[i][i]^2 orders identically (both terms non-negative)
    and avoids the square root.
    """
    ratio = Decimal(4) / Decimal(3)
    best, best_i = None, 0
    for i in range(n - 1):
        size = (ratio ** i) * H[i][i] * H[i][i]
        if best is None or size > best:
            best, best_i = size, i
    return best_i


def _rotate(H, m: int) -> None:
    """Givens rotation zeroing column m+1 into column m from row m down."""
    t0 = (H[m][m] * H[m][m] + H[m][m + 1] * H[m][m + 1]).sqrt()
    if t0 == 0:
        return
    t1, t2 = H[m][m] / t0, H[m][m + 1] / t0
    for i in range(m, len(H)):
        t3, t4 = H[i][m], H[i][m + 1]
        H[i][m] = t1 * t3 + t2 * t4
        H[i][m + 1] = -t2 * t3 + t1 * t4


def _relation(y, B, tol: Decimal, max_coeff: int):
    """Coefficients of the first column of B with small y entry, else None."""
    n = len(y)
    for i in range(n):
        if abs(y[i]) >= tol:
            continue
        coeffs = tuple(B[j][i] for j in range(n))
        if max(abs(a) for a in coeffs) < max_coeff:
            return coeffs
    return None


def _norm_bound(H) -> Decimal:
    """Paper's lower bound 1 / (max |H|) on the norm of any relation.

    NORM_SAFETY mirrors the reference implementations' conservative factor.
    """
    hmax = max(abs(v) for row in H for v in row)
    if hmax == 0:
        return Decimal("Infinity")
    return Decimal(1) / (hmax * NORM_SAFETY)


def _initial_state(X):
    """(y, H, B) after normalization, H construction and the initial reduction."""
    n = len(X)
    s = [Decimal(0)] * n
    acc = Decimal(0)
    for i in range(n - 1, -1, -1):
        acc += X[i] * X[i]
        s[i] = acc.sqrt()
    y = [X[i] / s[0] for i in range(n)]
    s = [si / s[0] for si in s]

    # H: lower triangular, H[i][i] = s[i+1]/s[i], H[i][j] = -y_i y_j / (s_j s_j+1)
    H = [[Decimal(0)] * n for _ in range(n)]
    for i in range(n):
        if i < n - 1:
            H[i][i] = s[i + 1] / s[i]
        for j in range(i):
            den = s[j] * s[j + 1]
            H[i][j] = -(y[i] * y[j]) / den if den != 0 else Decimal(0)

    # B starts as the identity; its columns are the candidate relations
    B = [[int(i == j) for j in range(n)] for i in range(n)]
    for i in range(1, n):
        for j in range(i - 1, -1, -1):
            _hermite_reduce(H, B, y, i, j)
    return y, H, B


def _iteration(H, B, y, n: int) -> None:
    """One PSLQ pass: gamma selection, swap, Givens rotation, reductions."""
    m = _select_index(H, n)
    y[m], y[m + 1] = y[m + 1], y[m]
    H[m], H[m + 1] = H[m + 1], H[m]
    for row in B:
        row[m], row[m + 1] = row[m + 1], row[m]
    if m < n - 2:
        _rotate(H, m)
    for i in range(m + 1, n):
        for j in range(min(i - 1, m + 1), -1, -1):
            _hermite_reduce(H, B, y, i, j)


def pslq(x, *, max_coeff: int = DEFAULT_MAX_COEFF, tol=None,
         max_steps: int = DEFAULT_MAX_STEPS,
         prec: int = DEFAULT_PREC) -> PslqResult:
    """Search for an integer relation among the values in ``x``.

    ``x`` may mix int, float, Fraction, Decimal and str. Returns a
    PslqResult; see the class for what each field guarantees. ``certified``
    distinguishes "proved absent below max_coeff" from "gave up".

    The default tolerance is ``max_coeff * 10^(2 - prec)``, i.e. it assumes
    the inputs are accurate to the working precision: callers whose values
    carry fewer significant digits (e.g. 15-digit floats, or 50-digit
    constants with max_coeff 10^6) must pass ``tol`` explicitly or raise
    ``prec`` accordingly.
    """
    if max_coeff < 1:
        raise ValueError("max_coeff must be positive")
    if prec < MIN_PREC:
        raise ValueError(f"prec must be at least {MIN_PREC} digits")
    values = list(x)
    n = len(values)
    if n < 2:
        raise ValueError("PSLQ needs at least two numbers")

    with localcontext() as ctx:
        ctx.prec = prec
        X = [_to_decimal(v) for v in values]
        if tol is None:
            tol = Decimal(max_coeff).scaleb(GUARD_DIGITS - prec)
        else:
            tol = Decimal(tol)

        # a zero entry is an exact relation on its own
        for i, v in enumerate(X):
            if v == 0:
                return PslqResult(tuple(int(j == i) for j in range(n)),
                                  True, 0, Decimal(0))

        y, H, B = _initial_state(X)
        for step in range(1, max_steps + 1):
            _iteration(H, B, y, n)
            relation = _relation(y, B, tol, max_coeff)
            if relation is not None:
                residual = abs(sum(Decimal(a) * v
                                   for a, v in zip(relation, X)))
                return PslqResult(relation, True, step, residual)
            if _norm_bound(H) >= max_coeff:
                return PslqResult(None, True, step, None)
        return PslqResult(None, False, max_steps, None)
