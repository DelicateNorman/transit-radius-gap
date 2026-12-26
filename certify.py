"""Check algebra, constants and selected error balances in the note."""

import json
from pathlib import Path
import sympy as S


def check(data):
    p = {k: S.Rational(v) for k, v in data.items()}
    k, z, y, A, r, x, t, lam = S.symbols("k z y A r x t lam", positive=True)

    def same(a, b):
        assert S.factor(a - b) == 0

    z2 = (1 + k) ** 2 - 4 * k * y
    chord2 = 4 - ((1 + z2 - k**2) ** 2 / z2)
    same(chord2, 16 * k * k * y * (1 - y) / z2)
    same(chord2 * 4 * k * k / z2, p["area_prefactor"] ** 2 * k**4 * y * (1 - y) / z2**2)
    assert p["area_prefactor"] > 0
    yr = (A / (2 * lam) - (1 - lam) * A**2 / (4 * lam)).subs(lam, k / (1 + k))
    same(z2.subs(y, yr), (1 + k - A) ** 2)
    arg = (r * r + z * z - k * k) / (2 * r * z)
    same(
        (2 * r * z * (1 - arg)).subs({r: 1 - x, z: 1 + k - A}),
        (A - x) * (2 * k - A + x),
    )
    same((k**2 / z2).subs(k, lam / (1 - lam)), lam**2 / (1 - 4 * lam * (1 - lam) * y))
    same(lam**2 / (1 - 4 * lam * (1 - lam)), lam**2 / (1 - 2 * lam) ** 2)
    same(p["leading_contact"] * 3 / 2, p["area_prefactor"])

    # Outer expansion by integrating the first two Taylor coefficients.
    c = S.diff(S.sqrt(1 - y) / (1 - 4 * lam * (1 - lam) * y), y).subs(y, 0)
    a = lam * S.diff(c * 3 / 5, lam) / (2 * lam)
    same(a, p["outer_derivative"] * (1 - 2 * lam))
    b = S.diff(a, lam)
    same(S.Matrix([[2, b], [2, b / 2]]).det(), p["determinant"])
    assert p["determinant"] > 0
    # I_{3/2} I_{1/2} = const I_2, including the normalization.
    same(
        p["dual_pi_factor"] * S.gamma(S.Rational(3, 2)) * S.gamma(S.Rational(1, 2)),
        S.pi,
    )
    m = S.sqrt(p["sqrt_multiplier_squared"])

    def contrast(a):
        return S.expand(
            (2**a - m)
            * sum((-1) ** (3 - i) * S.binomial(3, i) * (i + 1) ** a for i in range(4))
        )

    for power in [S.Integer(0), S.Integer(1), S.Integer(2), S.Rational(1, 2)]:
        same(contrast(power), 0)
    assert contrast(S.Rational(3, 2)).is_negative

    # Dilation uses w=(base h)^layer_power, with d=1-s^2.
    W, d, s = S.symbols("W d s", positive=True)
    sub = p["layer_factor"] * d / W * (1 - x / W)
    same(S.integrate(sub, (x, 0, W)), d)
    gamma = p["layer_power"]
    same(gamma * 3 / 2, 1)
    assert 4 * p["layer_factor"] / p["layer_width_base"] < 4
    tau, w = p["shift_power"], p["contrast_scale"]
    same(1 / (1 + gamma / 2), tau)
    same(w * 5 / 2, 1)
    same(1 - w * 3 / 2, w)
    assert min(3 * tau / 2, 2 * tau - w / 2, tau + w) > 1


if __name__ == "__main__":
    data = json.loads(Path("bench.json").read_text())
    check(data)
    print("geometry, contact powers, determinant, dual kernel, contrast and layer: OK")
    bad = []
    for k in data:
        try:
            check({**data, k: "0" if k != "layer_width_base" else "1"})
        except AssertionError:
            bad.append(k)
        else:
            raise ValueError("failed rejection for " + k)
    print(len(bad), "altered inputs rejected:", ", ".join(bad))
