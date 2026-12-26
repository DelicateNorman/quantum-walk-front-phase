"""Independent rotated-ray moments and lattice amplitudes by Bessel expansion."""

import json
import numpy as np
from scipy.integrate import quad_vec
from scipy.special import jv


def canonical(a, b, c):
    def f(x):
        y = 0
        for w, h in [(np.exp(1j * np.pi / 10), 1), (np.exp(9j * np.pi / 10), -1)]:
            z = w * x
            y += (
                h
                * w
                * np.exp(-(x**5) / 5 + 1j * (a * z**3 / 3 + b * z * z / 2 + c * z))
                * z ** np.arange(7)
            )
        return y / (2 * np.pi)

    m, e = quad_vec(f, 0, 6, epsabs=1e-11, epsrel=1e-12)
    if e > 1e-7:
        raise ValueError
    j = np.array([3, 2, 1])
    d = 1j * m[j] / j
    G = 2 * (d * m[0].conjugate()).real
    H = (
        2
        * (
            (-m[np.add.outer(j, j)] / np.outer(j, j)) * m[0].conjugate()
            + np.outer(d, d.conj())
        ).real
    )
    if np.linalg.norm(G) > 1e-8 or max(np.linalg.eigvalsh(H)) >= -0.04:
        raise ValueError
    return abs(m[0]) ** 2


def lattice(n, a, b, c):
    eps = (6 / n) ** 0.2
    s1 = -4 * n / 3 + 2 * a / (3 * eps**3) + 4 * c / (3 * eps)
    s2 = n / 6 - a / (3 * eps**3) - c / (6 * eps)
    u1 = -4 * b / (3 * eps**2)
    u2 = b / (12 * eps**2)
    z1, z2 = u1 - 1j * s1, u2 - 1j * s2
    m = np.arange(-2 * n, 2 * n + 1)
    l = -n - 2 * m
    B = np.sum(
        jv(l, abs(z1))
        * jv(m, abs(z2))
        * np.exp(1j * ((l + m) * np.pi / 2 + l * np.angle(z1) + m * np.angle(z2)))
    )
    k = 2 * np.pi * np.arange(16 * n) / (16 * n)
    A = np.mean(
        np.exp(
            1j
            * (
                n * k
                + s1 * np.sin(k)
                + u1 * np.cos(k)
                + s2 * np.sin(2 * k)
                + u2 * np.cos(2 * k)
            )
        )
    )
    if abs(A - B) > 1e-8:
        raise ValueError
    defect = abs((z2 * z1.conjugate() ** 2).real) / (abs(z1) ** 2 * abs(z2))
    return abs(A / eps) ** 2, defect / eps**3


if __name__ == "__main__":
    for row in json.load(open("peaks.json")):
        a, b, c = np.array(row[:3]) / 1e15
        val = canonical(a, b, c)
        if abs(val - row[-1] / 1e12) > 1e-9:
            raise ValueError
        print("ray intensity %.9f, predicted scaled defect %.6f" % (val, abs(b) / 4))
        for n in [80, 640, 5120, 40960]:
            y, d = lattice(n, a, b, c)
            print(n, "scaled probability %.6f defect %.6f" % (y, d))
        if abs(y - val) > 0.03 or abs(d - abs(b) / 4) > 0.06:
            raise ValueError
