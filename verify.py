"""Verify isolated stationary maxima of a canonical quintic diffraction intensity."""

import sys, json
from flint import arb as R, acb as Z, arb_mat as M, ctx

ctx.prec = 172
I = Z(0, 1)


def need(b):
    if not b:
        raise ValueError("invalid or inconclusive")


def jets(t):
    a, b, c = t
    need(abs(a) < 6 and abs(b) < 3 and abs(c) < 3)
    vals = [Z(0) for j in range(7)]
    for k in range(-1024, 1025):
        x = Z(R(k) / 128, R(1) / 4)
        y = (I * x * ((x * x / 5 + a / 3) * x * x + b * x / 2 + c)).exp()
        for j in range(7):
            vals[j] += y
            y *= x
    bound = R(0, R(1) / 10**29)
    m = [v / (256 * R.pi()) + Z(bound, bound) for v in vals]
    F = m[0]
    P = F.conjugate()
    ii = [3, 2, 1]
    d = [I * m[i] / i for i in ii]
    h = M(
        [
            [
                2 * (-m[i + j] * P / (i * j) + d[k] * d[l].conjugate()).real
                for l, j in enumerate(ii)
            ]
            for k, i in enumerate(ii)
        ]
    )
    return (F * P).real, M([[2 * (P * z).real] for z in d]), h


def check(row):
    need(type(row) == list and len(row) == 6 and all(type(x) == int for x in row))
    a, b, c, k, lo, hi = row
    need(8 <= k <= 15 and 0 < lo < hi <= 10**12 and hi - lo <= 1000)
    center = [R(x) / 10**15 for x in (a, b, c)]
    r = R(1) / 10**k
    box = [x + R(0, r) for x in center]
    value, d, J = jets(center)
    _, _, H = jets(box)
    need(H[0, 0] < 0 and H[0, 0] * H[1, 1] - H[0, 1] * H[1, 0] > 0 and H.det() < 0)
    try:
        A = J.inv()
    except (ValueError, ZeroDivisionError):
        raise ValueError
    E = M([[int(i == j) for j in range(3)] for i in range(3)]) - A * H
    U = A * d
    for i in range(3):
        need(abs(U[i, 0]) + r * sum(abs(E[i, j]) for j in range(3)) < r)
    # Strict concavity and the tangent at the center bound the local value.
    cap = value + r * sum(abs(x) for x in d.entries())
    need(lo < value * 10**12 and hi > cap * 10**12)
    return (lo, hi)


if __name__ == "__main__":
    data = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "peaks.json"))
    need(type(data) == list and 1 <= len(data) <= 32)
    for row in data:
        print("center divided by 10^15", row[:3], "intensity times 10^12", *check(row))
