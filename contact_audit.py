"""Independent quadratures for local ingredients, not a flux certificate."""

from mpmath import mp

mp.dps = 65
M = mp.mpf
k = 1 / M(8)
ell = k * (1 + M("0.005"))
B = 2 * ell
a = M("0.09")


def halflog():
    for step in ["1e-4", "1e-8", "1e-12"]:
        d = M(step)
        for x in (B - d, B + d):
            z = min(x, B)
            # t=z-v^2. Integrand now 2/sqrt(v^2+d).
            integral = mp.quad(
                lambda v: 2 / mp.sqrt(v * v + d), [0, mp.sqrt(d), mp.sqrt(z - a)]
            )
            pred = 2 * mp.log(mp.sqrt(x - a) + mp.sqrt(B - a)) - mp.log(d)
            err = abs(pred - integral)
            print("Abel", step, mp.sign(x - B), mp.nstr(err, 4))
            assert err < M("1e-44")


def kernel(s, z, x):
    radius = 1 - x
    # Half-angle evaluated from the Euclidean distances.
    val = (s * s - (radius - z) ** 2) / (4 * radius * z)
    return 4 * radius * mp.asin(mp.sqrt(max(0, val)))


def contact(s, inner, w):
    y = 1 - w if inner else w
    z = mp.sqrt((1 + s) ** 2 - 4 * s * y)
    u = z - 1 + s if inner else 1 + s - z
    sign = -1 if inner else 1
    val = mp.quad(lambda t: kernel(s, z, sign * u * t), [0, 1]) * u / w ** M("1.5")
    target = M(16) / 3 * (s / (1 + sign * s)) ** 2
    assert abs(val / target - 1) < 10 * w
    return val


def contacts():
    for w in [M("1e-5"), M("1e-10")]:
        out1, out2 = [contact(s, False, w) for s in (k, ell)]
        in1, in2 = [contact(s, True, w) for s in (k, ell)]
        mismatch = out1 / out2 * in2 - in1
        assert mismatch > 0
        print("inner residual / unit limb", mp.nstr(w, 2), mp.nstr(mismatch, 13))


def cusp():
    for w in [M("1e-3"), M("1e-5"), M("1e-7")]:
        for off in [0, M("0.5")]:
            z = 1 + ell - B - off * w

            def F(t):
                if not t:
                    return M(0)
                return (2 * (1 - abs(t)) + mp.log(abs(t))) * kernel(ell, z, B + w * t)

            # Amplitude w, width w; divide the result by w^(5/2)
            val = mp.quad(F, [-1, 0, off, 1]) / mp.sqrt(w)
            print("tent residual / w^(5/2)", mp.nstr(w, 2), off, mp.nstr(val, 9))
            assert abs(val) < 1


if __name__ == "__main__":
    halflog()
    contacts()
    cusp()
