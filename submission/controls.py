"""False witness tests for the interval certificate."""

import certify as c
import numpy as np


def reject(f, reason):
    try:
        f()
    except (ValueError, np.linalg.LinAlgError) as error:
        print(reason, "rejected:", str(error))
        return
    raise RuntimeError("accepted " + reason)


identity, at = c.make(0)
k, t, g = c.trial(at(0), 38, 40)
M = k + 40 * t + 1600 * g
K, L, G, R = at(20)
A = K + 40 * L + 1600 * G - R
reject(lambda: c.positive(A - M * identity, identity), "false unit multiplier")
reject(lambda: at(99), "inadequate tail")
c.nodes = (((20, 9811),) + c.nodes[0][1:], c.nodes[1])
reject(c.scalar_checks, "lowered tangent node")
# Spoil a proposed positive congruence even for a good matrix.
c.integer = lambda X: c.arb_mat(len(X), len(X))
reject(
    lambda: c.positive(A - (1 + (M - 1) * 9812 / 10000) * identity, identity),
    "zero witness",
)
