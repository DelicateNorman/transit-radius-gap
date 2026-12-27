"""Exact checks for the matched-contact lower bound, note pp. 12-19."""

from sympy import (
    Rational as Q,
    symbols,
    factor,
    diff,
    integrate,
    sqrt,
    log,
    pi,
    simplify,
    gamma,
)


def limit_depth(s, y, bound):
    # A_s(y) < bound, via the inverse depth relation
    return 1 + s > bound and 4 * s * y < bound * (2 + 2 * s - bound)


def check(base=Q(41, 48), start=Q(9, 100), tent=2, power=Q(2, 5), sign=1):
    x, t = symbols("x t", positive=True)
    half = Q(1, 2)
    k = Q(1, 8)
    large = (k + Q(3, 64)) * Q(101, 100)
    assert large < Q(7, 40) < Q(1, 5)
    assert 1 < Q(3, 2) * Q(101, 100) < 2
    assert limit_depth(Q(7, 40), Q(9, 8), Q(42, 100))
    assert limit_depth(k * Q(101, 100), Q(9, 8), Q(3, 10))
    assert limit_depth(k, Q(118, 100), Q(32, 100))
    assert 2 * k + start - Q(3, 10) > 0 and start < Q(1, 10)
    mean = integrate(2 * (1 - x) * (base + x / 2), (x, 0, half)) + integrate(
        2 * (1 - x) * (base + Q(1, 4)), (x, half, 1)
    )
    assert mean == 1
    # Use independent radii for the sign identity
    m, n = symbols("m n", positive=True)
    gap = (m / (1 + m)) ** 2 * ((1 + n) / (1 - n)) ** 2 - (m / (1 - m)) ** 2
    checkgap = (
        4 * m * m * (n - m) * (1 - m * n) / ((1 + m) ** 2 * (1 - m) ** 2 * (1 - n) ** 2)
    )
    assert factor(gap - sign * checkgap) == 0
    # Inverse of the square-root convolution on the first six monomials
    for i in range(6):
        B = gamma(i + 1) * gamma(Q(3, 2)) / gamma(i + Q(5, 2))
        H = gamma(i + Q(5, 2)) * gamma(half) / gamma(i + 3)
        assert simplify(2 / pi * B * H * (i + 2) * (i + 1)) == 1
    # Primitive for the half-integral (two positive square-root arguments)
    y, z = symbols("y z", positive=True)
    F = -2 * log(sqrt(y) + sqrt(z))
    assert simplify(-diff(F, y) - diff(F, z) - 1 / sqrt(y * z)) == 0
    # Match a pure -log cusp by a unit-width tent, retaining total mass.
    assert integrate(-log(t) - tent * (1 - t), (t, 0, 1)) == 0
    assert power * (1 + 1 + half) == 1 and 1 - power == Q(3, 5)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check()
    print("matched-contact identities passed")
    for bad in [
        dict(base=Q(5, 6)),
        dict(start=Q(1, 20)),
        dict(tent=1),
        dict(power=Q(1, 2)),
        dict(sign=-1),
    ]:
        try:
            check(**bad)
        except AssertionError:
            print("rejected", bad)
        else:
            raise AssertionError("invalid benchmark accepted")
