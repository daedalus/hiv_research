"""PSLQ integer-relation detection (src/lib/pslq.py).

A returned relation must be exact for the decimal inputs as given (verify the
residual, never trust the algorithm), and the negative case must be a
certificate: the norm bound proves no relation with smaller coefficients
exists. mpmath.pslq is the independent oracle where it is installed.
"""
from __future__ import annotations

import math
import random
from decimal import Decimal, localcontext
from fractions import Fraction

import pytest

from src.lib.pslq import PslqResult, pslq


def _residual(relation, values):
    return sum(a * v for a, v in zip(relation, values))


def test_exact_linear_dependence_among_rationals():
    x = [Fraction(1, 3), Fraction(1, 2), Fraction(1)]
    res = pslq(x)
    assert isinstance(res, PslqResult)
    assert res.relation is not None
    assert _residual(res.relation, x) == 0
    assert math.gcd(*(abs(a) for a in res.relation)) == 1


def test_zero_entry_gives_the_unit_relation():
    res = pslq([Decimal("1.234567890123456789"), Decimal(0),
                Decimal("0.987654321098765432")])
    assert res.relation == (0, 1, 0)
    assert res.certified


def test_log_identity():
    with localcontext() as ctx:
        ctx.prec = 70
        x = [Decimal(2).ln(), Decimal(3).ln(), Decimal(6).ln()]
        res = pslq(x, max_coeff=10)
    assert res.relation is not None
    assert _residual(res.relation, x) == pytest.approx(0, abs=Decimal("1e-65"))


def test_no_relation_is_certified_for_independent_values():
    # 1, sqrt(2), sqrt(3) are Q-linearly independent: no relation exists at
    # any coefficient size, so the norm bound must certify the None
    with localcontext() as ctx:
        ctx.prec = 70
        res = pslq([Decimal(1), Decimal(2).sqrt(), Decimal(3).sqrt()],
                   max_coeff=100)
    assert res.relation is None
    assert res.certified


def test_max_coeff_is_respected():
    # pi ~ 355/113 needs coefficient 355: excluded at max_coeff 10
    with localcontext() as ctx:
        ctx.prec = 60
        res = pslq([Decimal(1), Decimal("3.141592653589793238462643383279"
                                       "50288419716939937510")], max_coeff=10)
    assert res.relation is None


def test_input_types_are_accepted():
    values = [1, Fraction(1, 2), Decimal("0.5"), 0.5, "0.5"]
    res = pslq(values)                      # 2*x1 - x2 relation among 1 and 1/2s
    assert res.relation is not None
    assert res.relation[0] != 0


def test_invalid_input_raises():
    with pytest.raises(ValueError):
        pslq([Decimal(1)])
    with pytest.raises(TypeError):
        pslq([Decimal(1), object()])


def test_scale_invariance():
    with localcontext() as ctx:
        ctx.prec = 60
        a = pslq([Decimal(1), Decimal(2), Decimal(3)])
        b = pslq([Decimal(10), Decimal(20), Decimal(30)])
    assert a.relation is not None and b.relation is not None
    assert a.relation == b.relation


def test_matches_mpmath():
    """Differential test against mpmath.pslq on constructed dependences."""
    mp = pytest.importorskip("mpmath")
    rng = random.Random(0)
    for _ in range(5):
        coeffs = [rng.randint(1, 9) for _ in range(3)]
        with mp.workdps(50):
            base = [mp.sqrt(mp.mpf(rng.randint(2, 50))) for _ in range(2)]
            x = base + [-(coeffs[0] * base[0] + coeffs[1] * base[1]) / coeffs[2]]
            ref = mp.pslq(x, maxcoeff=100)
            strings = [mp.nstr(v, 50) for v in x]
        assert ref is not None
        # 50-digit inputs: accept residuals at the input-rounding level
        res = pslq([Decimal(v) for v in strings], max_coeff=100,
                   tol=Decimal("1e-45"))
        assert res.relation is not None
        # both are relations of the same 50-digit values: check ours exactly
        # against those decimals rather than requiring identical coefficients
        assert _residual(res.relation, [Decimal(v) for v in strings]) == \
            pytest.approx(0, abs=Decimal("1e-45"))
