"""Verify the strip minimization by convexity and one-sided secants (Arb)."""

from flint import arb, ctx

ctx.prec = 160
p = arb.pi()


def check(x):
    if not x:
        raise ArithmeticError("unresolved strip inequality")


# Alternating torsion series at t=0
m = arb(1) / 8
for j in range(1, 40, 2):
    m -= (-1) ** (j // 2) * 4 / ((p * j) ** 3 * (p * j / 2).cosh())
m = m.union(m - 4 / ((p * 41) ** 3 * (p * 41 / 2).cosh()))
check(m > arb("0.07367") and 4 * m - 1 / 23 - arb(1) / 4 > 0)
print("square torsion", m.str(18))


def gap(w):
    lo = arb(0)
    hi = p * p / w + w / 24 - 1
    check(hi > 0 and hi + 1 < 9 * p * p / w)

    def bc(f):
        return (w / 4).hypgeom_1f1(-f / 4, arb(1) / 2)

    check(bc(lo) > 0 and bc(hi) < 0)
    for i in range(72):
        c = (lo + hi) / 2
        v = bc(c)
        if v > 0:
            lo = c
        elif v < 0:
            hi = c
        else:
            raise ArithmeticError("unresolved boundary value")
    return lo.union(hi)


def L(w):
    return -(w * gap(w)).log()


for a, b in [("6.5", 8), (8, 11), (11, 15), (15, 23)]:
    a, b = arb(a), arb(b)
    s = 4 * m - 1 / a - 4 * (L(b + arb(1) / 4) - L(b))
    check(s > arb("0.008"))
    print("derivative on", float(a), float(b), "greater than 0.008")

a = arb("5.841700")
b = arb("5.841701")
h = arb("0.00000001")
s = 4 * m - 1 / a - (L(a) - L(a - h)) / h
t = 4 * m - 1 / b - (L(b + h) - L(b)) / h
check(s < 0 and t > 0)
print("minimizer between 5.841700 and 5.841701")
# For a<=w<=b, bound linear term directly and use monotonicity of gap
val = (4 * m * a + gap(b).log()).union(4 * m * b + gap(a).log())
check(val > arb("1.589945") and val < arb("1.589947"))
print("minimum between 1.589945 and 1.589947")
