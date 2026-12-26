"""Independent numerical diagnostics. Sampled peaks are not certified suprema."""

import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss


def lens(k, y):
    z = mp.sqrt((1 + k) ** 2 - 4 * k * y)
    half = mp.sqrt((1 + k - z) * (z + 1 - k) * (z - 1 + k) * (z + 1 + k)) / 2
    return (
        mp.acos((z * z + 1 - k * k) / (2 * z))
        + k * k * mp.acos((z * z + k * k - 1) / (2 * z * k))
        - half
    )


def checks():
    mp.mp.dps = 58
    print(
        "k         relative contact errors (outer, inner)     scaled derivative error"
    )
    for k in [mp.mpf(1) / 10, mp.mpf(3) / 20, mp.mpf(1) / 5]:
        lam = k / (1 + k)
        e = mp.mpf("1e-12")
        outer = lens(k, e) / (mp.mpf(16) / 3 * lam**2 * e ** mp.mpf("1.5")) - 1
        inner = (mp.pi * k * k - lens(k, 1 - e)) / (
            mp.mpf(16) / 3 * (k / (1 - k)) ** 2 * e ** mp.mpf("1.5")
        ) - 1
        a = 1 + k - mp.sqrt((1 + k) ** 2 - 4 * k * e)
        d = (
            mp.diff(lambda p: mp.log(lens(mp.exp(p) / (1 - mp.exp(p)), e)), mp.log(lam))
            - 2
        ) / a
        der = d - mp.mpf(6) / 5 * (1 - 2 * lam)
        print(
            f"{float(k):.3f} {float(outer):20.9e} {float(inner):17.9e} {float(der):20.9e}"
        )
        assert max(abs(outer), abs(inner), abs(der)) < 1e-10
    # Do a direct radial quadrature with a square-root limb profile.
    # Shift the contact by w^2 and compare its two-scale contrast.
    k = mp.mpf(3) / 20
    c = mp.mpf("0.8")

    def flux(u):
        z = mp.sqrt((1 - k) ** 2 + 4 * k * u)

        def integrand(r):
            angle = mp.acos(min(1, (r * r + z * z - k * k) / (2 * r * z)))
            return 2 * r * angle * (c + mp.mpf("0.3") * mp.sqrt(1 - r * r))

        return mp.quad(integrand, [z - k, (1 + z - k) / 2, 1])

    def contrast(P, w):
        def D(w):
            return P(4 * w) - 3 * P(3 * w) + 3 * P(2 * w) - P(w)

        return D(2 * w) - mp.sqrt(2) * D(w)

    print("shifted inner contrast ratio for I=0.8+0.3 mu (target 1)")
    for w in map(mp.mpf, ["1e-3", "1e-5", "1e-7"]):
        val = contrast(lambda u: flux(u - w * w), w)
        ref = (
            -c
            * mp.mpf(16)
            / 3
            * (k / (1 - k)) ** 2
            * contrast(lambda u: u ** mp.mpf("1.5"), w)
        )
        print(mp.nstr(w, 3), mp.nstr(val / ref, 13))
    assert abs(val / ref - 1) < mp.mpf("0.003")


def offsets(k, h, radii, order=48):
    """Fractional loss change by radial integration, at original separations radii."""
    s = 1 - h
    z = s * np.array(radii, float).reshape((-1, 1))
    d = 1 - s * s
    w = (4 * h) ** (2 / 3)
    nodes, weights = leggauss(order)
    phase = np.pi * (nodes + 1) / 4

    def calc(scale, triangular):
        lo = np.clip(1 - (z + s * k) ** 2, 0, scale)
        hi = np.clip(1 - (z - s * k) ** 2, 0, scale)
        X = lo + (hi - lo) * np.sin(phase) ** 2
        r = np.sqrt(1 - X)
        # atan2 is stable near the two tangencies.
        disc = np.maximum(
            0, ((r + z) ** 2 - (s * k) ** 2) * ((s * k) ** 2 - (r - z) ** 2)
        )
        P = np.arctan2(np.sqrt(disc), r * r + z * z - (s * k) ** 2) / np.pi
        factor = (2 * d / w) * (1 - X / w) if triangular else 1
        return np.sum(
            (hi - lo) * P * factor * np.sin(2 * phase) * weights * np.pi / 4, axis=1
        )

    return (calc(d, False) - calc(w, True)) / (s * s)


def experiment(order=48):
    for p in range(3, 9):
        h = 10.0 ** (-p)
        w = (4 * h) ** (2 / 3)
        row = []
        for k in (1 / 8, 1 / 8 + 3 / 128):
            b = np.sqrt((1 + k) ** 2 - 4 * k / (1 - 0.4**2))
            z = np.concatenate(
                [
                    np.linspace(b, 1 + k + 4 * w, 361),
                    1 - k + w * np.linspace(-2, 2, 501),
                    1 + k + w * np.linspace(-2, 2, 501),
                ]
            )
            row.append(max(abs(offsets(k, h, z[z >= b], order))))
        yield h, *row


if __name__ == "__main__":
    checks()
    print("h         sampled errors, gap parameter g=1/64       max/h^(4/3)")
    for (h, a, b), (_, u, v) in zip(experiment(), experiment(96)):
        assert max(abs(a - u), abs(b - v)) < h ** (4 / 3) * 1e-6
        print(f"{h:.0e}   {a:18.10e} {b:18.10e} {max(a, b) / h ** (4 / 3):16.9f}")
