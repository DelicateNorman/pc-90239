"""Certified comparison through 40. Arb is the only numerical trust needed.

NumPy proposes integer witnesses; the eigensolver and Cholesky factorization
are NOT used to certify anything. Derived from our PC-90239 proposal check.py.
"""

from functools import cache
from flint import arb, arb_mat, ctx
import numpy as np

ctx.prec = 100
pi = arb.pi()
N = 16
fields = (0, 10, 20, 26, 31, 35, 38, 40)
# Shape in hundredths; multiplier in ten-thousandths
nodes = (
    ((20, 9812), (30, 9574), (45, 8987), (62, 7950), (80, 6424), (100, 2295)),
    ((0, 10328), (50, 9037), (80, 6424), (100, 2295)),
)


def require(c, why):
    if not c:
        raise ValueError(why)


def scalar_checks():
    for row in nodes:
        for (a, x), (b, y) in zip(row, row[1:]):
            t = arb(a + b) / 200
            for s, f in [(a, x), (b, y)]:
                require(
                    (1 - t * s / 100) ** 2 < (1 - t * t) * (arb(f) / 10000) ** 2,
                    "tangent",
                )
    require(2 * pi * pi > 19 and 1 + arb("0.2295") * arb("40.11") < 19, "floor")
    u = arb(188) / 10000
    require(2 * u * (1 + u * 4011 / 1189) < arb(1) / 25, "inner determinant")


@cache
def one(m, p):
    odd = (m + p) % 2
    identity = int(m == p)
    u = m * m - p * p
    X = -8 * m * p / (pi**2 * u**2) if odd else arb(0)
    D = arb(4 * m * p) / u if odd else arb(0)
    C = arb(0) if odd else (-arb(1) / 2 if identity else arb(-2 * m * p) / u)

    def F(k):
        if not k:
            return arb(1) / 80
        h = 1 / (pi * k) ** 2
        return h - 24 * h * h

    T = (
        arb(0)
        if odd
        else (
            arb(1) / 12 - 1 / (2 * pi * pi * m * m)
            if identity
            else 8 * m * p / (pi * u) ** 2
        )
    )
    W = arb(0) if odd else F(m - p) - F(m + p)
    return identity, X, D, C, T, W


def entry(r, c):
    m, n = r
    p, q = c
    i, x, d, u, s, g = one(m, p)
    j, y, e, v, t, h = one(n, q)
    linear = (-1) ** (p % 2) * (x * e - d * y)
    ll = pi * pi * (s * n * n * j + t * m * m * i) - u * one(q, n)[3] - v * one(p, m)[3]
    gg = (g * j + 2 * s * t + h * i) / 16
    return (
        i * j,
        (pi * m) ** 2 * i * j,
        (pi * n) ** 2 * i * j,
        linear,
        s * j / 4,
        t * i / 4,
        ll,
        gg,
    )


def make(o):
    pairs = [
        (i, j) for i in range(1, N + 1) for j in range(1, N + 1) if (i + j) % 2 == o
    ]
    if not o:
        require(pairs[0] == (1, 1), "order")
    n = len(pairs)
    identity, Kx, Ky, L, X, Y, LL, GG = [
        arb_mat(n, n, list(c))
        for c in zip(*(entry(i, j) for i in pairs for j in pairs))
    ]
    EL = LL - L * L
    EG = GG - (X + Y) * (X + Y)

    def at(node):
        s = arb(node) / 100
        u = 1 - s * s
        h = (N + 1) * pi * (1 - s).sqrt() - 40 * (u / 8).sqrt()
        gap = h * h - 54
        require(h > 0 and gap > 0, "high modes")
        R = (
            u
            * u
            / gap
            * (arb(7) / 5 * 40**2 * EL + arb(7) / 2 * 40**4 * (1 + s) ** 2 * EG)
        )
        return (1 - s) * Kx + (1 + s) * Ky, u * L, u * ((1 - s) * X + (1 + s) * Y), R

    return identity, at


def mid(A):
    return np.array([float(x) for x in A.entries()]).reshape(A.nrows(), A.ncols())


def integer(A):
    return arb_mat(np.rint(A).astype(np.int64).tolist())


def trial(square, a, b):
    t = (a + b) / 2
    K, L, G, _ = square
    col = np.linalg.eigh(mid(K + t * L + (t * t) * G))[1][:, :1]
    v = integer(col * 2**32)
    q = v.transpose()
    n = (q * v)[0, 0]
    require(n > 0, "trial")
    return [(q * M * v)[0, 0] / n for M in (K, L, G)]


def positive(A, identity):
    P = np.linalg.cholesky(mid(A))
    U = integer(np.linalg.inv(P.T) * 2**34)
    E = (U.transpose() * (A * U)) / arb(2**68) - identity
    require(
        A.nrows() <= 128 and all(abs(x) < arb(1) / 256 for x in E.entries()),
        "congruence",
    )


def run():
    scalar_checks()
    for o in range(2):
        identity, at = make(o)
        if not o:
            square = at(0)
            trials = {(a, b): trial(square, a, b) for a, b in zip(fields, fields[1:])}
        for node, f in (() if o else ((0, 0),)) + nodes[o][:-1]:
            K, L, G, R = at(node)
            count = 0
            for (a, b), (k, linear, g) in trials.items():
                for x, y in [(a, a), (a, b), (b, b)]:
                    c = arb(x + y) / 2
                    M = k + c * linear + x * y * g
                    require(1 < M and M < arb(4111) / 100, "upper")
                    goal = 1 + (M - 1) * f / 10000 if f else arb(53)
                    require(goal < 54, "tail target")
                    A = (K - R) + c * L + x * y * G - goal * identity
                    if not f:
                        for j in range(identity.nrows()):
                            A[j, 0] = A[0, j] = int(j == 0)
                    positive(A, identity)
                    count += 1
            print("parity", o, "shape", node, "/100: certified", count, flush=True)
    print("all field intervals and shapes certified through 40")


if __name__ == "__main__":
    run()
