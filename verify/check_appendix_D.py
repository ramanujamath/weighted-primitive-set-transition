"""Appendix D / Lemma 6.4: the finite-error comparison on [7/4, 46/25].

(1) signed integrals of Table 7 (part 1 and inequalities (6.4), (6.5));
(2) the finite error sum on eleven intervals covering [7/4, 183/100];
(3) inequalities (6.6) and (6.7) on the two conditional intervals.
Run time: a few minutes.
"""
from grid import *
from math import factorial
import sys

R = Report("Appendix D: finite-error comparison (Lemma 6.4)")
N = 10000
c = LOG2

# ---- part (1): Table 7
rows = [(Fr(7, 4), Fr(46, 25), 32, None), (Fr(183, 100), Fr(367, 200), 4, Fr(19, 40)),
        (Fr(367, 200), Fr(46, 25), 4, Fr(97, 200))]
for a, b, base, kJ in rows:
    IF, cF = signed_integral(a, b, base, 1, "F")
    R.check(f"Table 7 [{a},{b}] base {base} F (k=1): integral > 0", IF > 0,
            f"lower bound {IF:.6f}; sign change at {cF}")
    if kJ is not None:
        IJ, cJ = signed_integral(a, b, base, kJ, "J")
        R.check(f"Table 7 [{a},{b}] base {base} J (k={kJ}): integral > 0", IJ > 0,
                f"lower bound {IJ:.6f}; sign change at {cJ}")
        R.check(f"   k = {kJ} <= 5/6 (so phi_J = 0 is valid on [0,1/16])", kJ <= Fr(5, 6))


# ---- bounds for G and P on an interval
def g_minus(a):
    v = 2 - a
    x = Fr(922, 1000) * v - v * v / 4
    assert x > 0
    s = sum(x ** j / factorial(j) for j in range(21))
    return (euler_product_E(a, 31) * Iv(s) / 2).lo


def g_plus(b):
    v = 2 - b
    y = Fr(923, 1000) * v - Fr(39, 200) * v * v
    assert 0 < y < 1
    s = sum(y ** j / factorial(j) for j in range(41)) + y ** 41 / factorial(41) / (1 - y / 42)
    dl = Iv(b * b / (2 * (N - b)))
    return (euler_product_E(b, N) / (2 * (1 - dl)) * Iv(s)).hi


def p_minus(a, b):
    s = Iv(a) / (2 * c ** a)
    for p in PRIMES_10K[1:]:
        s = s + Iv(a) / (p * LN(p) ** b)
    return s.lo


# ---- part (2)
intervals = [(Fr(i, 100), Fr(i + 1, 100)) for i in range(175, 182)] + \
            [(Fr(i, 400), Fr(i + 1, 400)) for i in range(728, 732)]
R.check("part 2 intervals cover [7/4, 183/100]",
        intervals[0][0] == Fr(7, 4) and intervals[-1][1] == Fr(183, 100) and
        all(intervals[i][1] == intervals[i + 1][0] for i in range(len(intervals) - 1)))
rcache = {}
for a, b in intervals:
    if b not in rcache:
        rcache[b] = inverse_zeta_lower(b)
    r = rcache[b]
    gm = g_minus(a)
    err = ZERO
    for n in range(3, 32):
        Om = big_omega(n)
        Ln = LN(n)
        w_up = UP.divide(hi(b ** Om), UP.multiply(Decimal(n), pow_lo(Ln.lo, dec_exact(a))))
        I = mellin_lower(r, n)
        gv_lo = DN.multiply(DN.multiply(gm, lo(a ** Om)), DN.divide(DN.multiply(Ln.lo, I), Decimal(n)))
        e = UP.subtract(w_up, gv_lo)
        if e > 0:
            err = UP.add(err, e)
    margin = DN.subtract(DN.subtract(p_minus(a, b), g_plus(b)), err)
    R.check(f"part 2 [{a},{b}]: p^-(a,b) - g^+(b) - sum e_ab(n) > 1/100", margin > hi(Fr(1, 100)),
            f"margin {margin:.6f}, error sum {err:.6f}")

# ---- part (3)
for a, b, k in [(Fr(183, 100), Fr(367, 200), Fr(19, 40)), (Fr(367, 200), Fr(46, 25), Fr(97, 200))]:
    pm, gp = p_minus(a, b), g_plus(b)
    m32 = DN.subtract(pm, gp)
    w3 = (Iv(b) / (3 * LN(3) ** a)).hi
    m33 = DN.subtract(DN.subtract(pm, w3), UP.divide(UP.multiply(gp, hi(1 - a / 3)), lo(k)))
    R.check(f"(6.6) on [{a},{b}]: p^- - g^+ > 1/200", m32 > hi(Fr(1, 200)), f"{m32:.6f}")
    R.check(f"(6.7) on [{a},{b}]: p^- - w3 - g^+(1-a/3)/k > 1/50", m33 > hi(Fr(1, 50)), f"{m33:.6f}")
sys.exit(R.write("outputs/check_appendix_D.txt"))
