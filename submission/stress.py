"""Independent diagnostics, not inputs to the proof. Assertions required."""

from math import factorial
import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.linalg import eigvalsh, eigh
from scipy.optimize import brentq
import mpmath as mp

assert __debug__


# Direct two-dimensional Gauss integration of the differential images.
# Complex basis with opposite index ordering, no phases. Compute residual
# functions at quadrature points before forming Gram matrices.
def raw(o):
    x, w = leggauss(72)
    x = x / 2
    w = w / 2
    e = np.pi * np.arange(1, 17)[None, :]
    S = np.sqrt(2 * w[:, None]) * np.sin((x[:, None] + 0.5) * e)
    D = np.sqrt(2 * w[:, None]) * np.cos((x[:, None] + 0.5) * e) * e
    n, m = np.indices((16, 16))
    keep = (m + n) % 2 == o
    i, j = m[keep], n[keep]

    def product(A, B):
        return (A[:, None, i] * B[None, :, j]).reshape(-1, len(i))

    P = product(S, S)
    dx, dy = product(D, S), product(S, D)
    X = product(x[:, None] ** 2 * S, S) / 4
    Y = product(S, x[:, None] ** 2 * S) / 4
    L = product(x[:, None] * S, D) - product(D, x[:, None] * S)

    def residual(M):
        T = M - P @ (P.T @ M)
        return T.T @ T

    return (
        dx.T @ dx,
        dy.T @ dy,
        P.T @ X,
        P.T @ Y,
        1j * (P.T @ L),
        residual(L),
        residual(X + Y),
    )


def matrices():
    cuts = [0, 10, 20, 26, 31, 35, 38, 40]
    trials = {}
    count = 0
    best = 1e9
    for o, grid in enumerate(
        [
            [
                (0, None),
                (0.2, 0.9812),
                (0.3, 0.9574),
                (0.45, 0.8987),
                (0.62, 0.795),
                (0.8, 0.6424),
            ],
            [(0, 1.0328), (0.5, 0.9037), (0.8, 0.6424)],
        ]
    ):
        kx, ky, X, Y, L, el, eg = raw(o)
        for a, b in zip(cuts, cuts[1:]):
            if not o:
                t = (a + b) / 2
                trials[b] = eigh(kx + ky + t * L + t * t * (X + Y))[1][:, 0]
            for s, f in grid:
                u = 1 - s * s
                gamma = (17 * np.pi * np.sqrt(1 - s) - 40 * np.sqrt(u / 8)) ** 2 - 54
                tail = u**2 / gamma * (2240 * el + 8960000 * (1 + s) ** 2 * eg)
                for x, y in [(a, a), (a, b), (b, b)]:
                    V = (x + y) / 2 * L + x * y * ((1 - s) * X + (1 + s) * Y)
                    H = (1 - s) * kx + (1 + s) * ky + u * V - tail
                    if not o and s == 0:
                        v = trials[b]
                        trials[(x, y, b)] = (v.conj() @ (kx + ky + V) @ v).real
                    if f is None:
                        margin = eigvalsh(H[1:, 1:])[0] - 53
                    else:
                        bound = trials[x, y, b]
                        margin = eigvalsh(H)[0] - 1 - f * (bound - 1)
                        if o == 0 and s == 0.2 and x == y == 40:
                            # Stricter claim f=1 fails even without a tail correction
                            assert eigvalsh(H + tail)[0] < bound - 0.7
                    count += 1
                    best = min(best, margin)
    print("direct quadrature, matrices", count, "least margin %.7f" % best)
    assert count == 189 and best > 0.008
    print("spurious multiplier 1 rejected at s=.2 B=40")


def strip():
    # Independent of Kummer and the strip expansion for the torsion.
    # Heat evolution S, using its image series at short times and the
    # eigenfunction series later. The free heat path variance is 2v.
    from scipy.integrate import quad
    from scipy.special import erfc

    n = np.arange(12)
    signs = (-1.0) ** n
    j = 2 * n + 1

    def heat(v):
        if v < 0.02:
            return 1 - 2 * np.sum(signs * erfc(j / (4 * np.sqrt(v))))
        return 4 / np.pi * np.sum(signs / j * np.exp(-(np.pi**2) * j * j * v))

    m = quad(
        lambda v: heat(v) ** 2, 0, 3, points=[0.02, 0.1], epsabs=1e-14, epsrel=1e-13
    )[0]
    assert abs(m - 0.0736713532815138) < 1e-13
    # Even oscillator on the full unit interval by Galerkin, using
    # Hellmann-Feynman on the lowest branch.
    x, q = leggauss(260)
    j = np.arange(1, 100, 2) * np.pi
    P = np.cos(x[:, None] * j / 2) * np.sqrt(q[:, None])
    V = P.T @ ((x[:, None] / 2) ** 2 * P)

    def objective(w):
        vals, vecs = eigh(np.diag(j * j / w) + w * V)
        gap = vals[0] - 1
        v = vecs[:, 0]
        return 4 * m * w + np.log(gap), 4 * m + v @ (
            V - np.diag(j * j / w**2)
        ) @ v / gap

    w = brentq(lambda w: objective(w)[1], 5, 6, xtol=1e-13)
    d = objective(w)[0]
    print("heat integral %.14f; strip w=%.10f D=%.10f" % (m, w, d))
    assert 5.8417 < w < 5.841701 and 1.589945 < d < 1.589947
    assert all(objective(s)[1] * (s - w) > 0 for s in np.geomspace(0.25, 40, 130))


def spectrum():
    # Gaussian distances by tensor-product Hermite integration including
    # strong anisotropy. Orthogonalize the actual analytic monomials.
    nodes, weights = np.polynomial.hermite.hermgauss(20)
    for h in [0.04, 0.3, 0.5]:
        rho = 0.7
        delta = h * (1 - h)
        z = (nodes[:, None] / np.sqrt(h) + 1j * nodes / np.sqrt(1 - h)) / rho
        M = np.vander(z.ravel(), 8, increasing=True)
        Q = np.sqrt(np.outer(weights, weights).ravel() / (rho * rho * np.sqrt(delta)))
        vals = abs(np.linalg.qr(Q[:, None] * M, mode="r").diagonal()) ** 2
        formula = [
            np.pi
            * factorial(j)
            / (rho**2 * np.sqrt(delta) * (2 * rho * rho * delta) ** j)
            for j in range(8)
        ]
        assert np.allclose(vals, formula, rtol=1e-11, atol=0)
    print("24 Gaussian distances match")
    mp.mp.dps = 140
    for j in range(5):
        prev = 1
        for B in [100, 200, 400]:
            guess = (
                mp.mpf(B) ** (j + 2) * mp.exp(-mp.mpf(B) / 2) / (2**j * factorial(j))
            )
            ratio = mp.findroot(
                lambda x: mp.hyp1f1(-x * guess / (2 * B), j + 1, B / 2),
                (0.7, 1.1),
                tol=mp.mpf("1e-48"),
            )
            assert abs(ratio - 1) < prev
            prev = abs(ratio - 1)
        assert prev < 0.03
        print("unit disk j", j, "B=400 exact mode / asymptotic", mp.nstr(ratio, 10))


if __name__ == "__main__":
    matrices()
    strip()
    spectrum()
