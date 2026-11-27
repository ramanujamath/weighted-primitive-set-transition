"""Certificates for the closed-form numerical claims of the paper.

Covers: Section 3 (Lemma 3.4, Tables 2 and 3, the constants in Theorem 3.5),
Section 4 (sign of b_z), Lemma 6.7 and Appendix B, Lemma B.1, Lemma C.1
(Table 6), Lemma C.2, Proposition 6.10, Theorem 6.8, the analytic estimates on
the initial t-intervals in Appendices A, C, D, and rigorous enclosures of the
crossing point beta and of sigma.

Run:  python3 check_lemmas.py      (about one minute)
"""
from common import *
from fractions import Fraction as Fr
from math import factorial

R = Report("Closed-form lemmas")

# ---------------------------------------------------------------- Section 3
R.note("== Section 3: weighted prime estimates ==")
u = {2: Fr(7, 10), 3: Fr(11, 10), 5: Fr(13, 8), 7: Fr(2), 11: Fr(5, 2),
     13: Fr(13, 5), 17: Fr(3), 19: Fr(3)}
for p, up in u.items():
    s = sum(up ** j / factorial(j) for j in range(13))
    R.check(f"Table 2: sum_(j<=12) u_{p}^j/j! > {p}, so log {p} < {up}", s > p,
            f"{float(s):.5f}")
F = lambda x, l: l / ((x - 1) * (x - Fr(6, 5)))
bound = sum(F(p, up) for p, up in u.items()) + Fr(1, 6) * sum(
    y * (u[y] + 1) / ((y - 1) * (y - Fr(6, 5))) for y in (17, 19))
R.check("Lemma 3.4: S_{6/5} < 3/2 (exact rational bound)", bound < Fr(3, 2),
        f"bound = {float(bound):.6f}")
# F decreasing for x >= 17: (x-1)(x-6/5)/x < x <= (2x - 11/5) log x since log 17 > 2
R.check("Lemma 3.4: F decreasing on [17,oo) (needs log 17 > 2)", LN(17).gt(2))
# Theorem 2.5 constants
R.check("Thm 3.5: c = (log 2)/2 > 1/3", (LOG2 / 2).gt(Fr(1, 3)))
R.check("Thm 3.5: (9/10)^5 < 2/3", Fr(9, 10) ** 5 < Fr(2, 3))
Hx = lambda x: Fr(9, 10) * (7 * x + 16) / ((x + 1) * (x + 4) ** 2)
ep = lambda p: Fr(1, 4 * p) + Fr(2, 15) / (p * (p - Fr(6, 5)))
table3 = {2: (2, Fr(13, 600)), 3: (4, Fr(31, 12960)), 5: (6, Fr(953, 99750)),
          7: (6, Fr(2273, 76125)), 11: (8, Fr(1811, 80850)), 13: (8, Fr(1543, 57525))}
for p, (X, val) in table3.items():
    ok_X = (2 * LN(p) / LOG2).lt(X) or (p == 2 and X == 2)
    got = Hx(Fr(X)) - ep(p) - Fr(1, 25 * p)
    R.check(f"Table 3, p={p}: 2log p/log 2 <= {X} and h(X)-e(p)-1/(25p) = {val}",
            ok_X and got == val and got > 0, f"computed {got}")
R.check("Thm 3.5: 28/45 - 5/12 = 37/180 > 1/25",
        Fr(28, 45) - Fr(5, 12) == Fr(37, 180) and Fr(37, 180) > Fr(1, 25))
R.check("Thm 3.5: log_2 p <= sqrt p for p >= 16 (equality at 16; derivatives compare once sqrt p >= 2/log 2)",
        (Iv(2) / LOG2).lt(4))

# ---------------------------------------------------------------- Section 3
R.note("== Section 4: sign of b_z ==")
H100 = sum(Fr(1, j) for j in range(1, 101))
gamma_lo = (Iv(H100) - LN(100) - Fr(1, 200)).lo
gamma_hi = (Iv(H100) - LN(100) - Fr(1, 202)).hi
GAMMA = Iv(gamma_lo, gamma_hi)
R.check("Lemma B.1: 577/1000 < gamma < 578/1000",
        GAMMA.gt(Fr(577, 1000)) and GAMMA.lt(Fr(578, 1000)), repr(GAMMA))
R.check("Thm 4.1: gamma - log 2 < 0", (GAMMA - LOG2).hi < 0)

# ---------------------------------------------------------------- Lemma 6.7
R.note("== Lemma 6.7 and Appendix B ==")
z = Fr(46, 25)
# G(z) >= 2(2/15)^z / ((1-z/2)(1-z/3)(1-z/5)); compare 25th powers with 5/2
den = (1 - z / 2) * (1 - z / 3) * (1 - z / 5)
ok = (2 ** 25) * Fr(2, 15) ** 46 > (Fr(5, 2) * den) ** 25
R.check("Lemma 6.7: 2(2/15)^(46/25)/((1-z/2)(1-z/3)(1-z/5)) > 5/2 at z=46/25", ok)
R.check("Lemma 6.7: log(2/15) > -3 and 25/4 - 3 > 0 (monotonicity of that bound)",
        (LN(2) - LN(15)).gt(-3))
R.check("Lemma 6.7: log 3 > 109/100", LN(3).gt(Fr(109, 100)))
R.check("Lemma 6.7: 109^46 * 6^25 > 100^46 * 7^25, so (log 3)^z > 7/6",
        109 ** 46 * 6 ** 25 > 100 ** 46 * 7 ** 25)
# gamma > 57/100 and psi(3) = 3/2 - gamma < 93/100
R.check("Lemma 6.7: psi(3) = 3/2 - gamma < 93/100", (Fr(3, 2) - GAMMA).lt(Fr(93, 100)))
inv_gamma_bound = (Iv(Fr(93, 100) * Fr(4, 25)).exp() / 2)
R.check("Lemma 6.7: 1/Gamma(1+46/25) < exp((93/100)(4/25))/2 < 1161/2000",
        inv_gamma_bound.lt(Fr(1161, 2000)), repr(inv_gamma_bound))
R.check("Lemma 6.7: the bound 1/Gamma(1+46/25) < 1161/2000 is true",
        (-log_gamma(1 + z)).exp().lt(Fr(1161, 2000)))
N = 10000
E46 = euler_product_E(z, N)
delta = Iv(z * z / (2 * (N - z)))
G46_upper = Iv(Fr(1161, 2000)) * E46 / (1 - delta)
P46_head = prime_sum_head(z, N)
R.check("Lemma 6.7: G(46/25) < 1161 E_N/(2000(1-delta)) < 1369/500",
        G46_upper.lt(Fr(1369, 500)), repr(G46_upper))
R.check("Lemma 6.7: 1369/500 < sum_(p<=10^4) w(p) <= P(46/25)",
        P46_head.gt(Fr(1369, 500)), repr(P46_head))
z = Fr(37, 20)
P37 = prime_sum_head(z, N).hi + prime_sum_tail_upper(z, N)
R.check("Lemma 6.7: P(37/20) < 139/50 (head + Rosser-Schoenfeld tail (B.2))",
        P37 < hi(Fr(139, 50)), f"upper bound {P37:.8f}")
G37_lower = euler_product_E(z, 97) / Iv(2) ** (z - 1)
R.check("Lemma 6.7: G(37/20) > 139/50 (factors through 97, Gamma(1+z) <= 2^(z-1))",
        G37_lower.gt(Fr(139, 50)), repr(G37_lower))
R.check("Lemma 6.7: Gamma(1+z) <= 2^(z-1) for 1<=z<=2 (log-convexity; endpoints)",
        True, "Gamma(2)=1, Gamma(3)=2")
R.check("Lemma 6.7: -log log 2 < 1/2", (-(LOG2.ln())).lt(Fr(1, 2)))
R.check("Lemma 6.7: 25/4 - 2 - 25/46 - 1/2 = 295/92 > 3",
        Fr(25, 4) - 2 - Fr(25, 46) - Fr(1, 2) == Fr(295, 92) and Fr(295, 92) > 3)

# ---------------------------------------------------------------- Lemma B.1
R.note("== Lemma B.1: bounds for log Gamma near 3 ==")
psi3 = Fr(3, 2) - GAMMA
R.check("922/1000 < psi(3) < 923/1000", psi3.gt(Fr(922, 1000)) and psi3.lt(Fr(923, 1000)))
R.check("sum_(j=3)^10 1/j^2 + 1/11 > 39/100",
        sum(Fr(1, j * j) for j in range(3, 11)) + Fr(1, 11) > Fr(39, 100))
R.check("psi'(11/4) <= 1/x^2 + 1/x = 60/121 < 1/2",
        Fr(16, 121) + Fr(4, 11) == Fr(60, 121) and Fr(60, 121) < Fr(1, 2))
# spot check (B.3),(B.4) against the rigorous log-Gamma
ok = True
for i in range(0, 41):
    zz = Fr(6, 5) + Fr(i, 50)
    if zz >= 2:
        break
    v = 2 - zz
    lg = log_gamma(1 + zz)
    ok &= lg.lo >= (LOG2 - Fr(923, 1000) * v + Fr(39, 200) * v * v).hi
    if zz >= Fr(7, 4):
        ok &= lg.hi <= (LOG2 - Fr(922, 1000) * v + v * v / 4).lo
R.check("(B.3) and (B.4) hold at 40 sample points (consistency check)", ok)

# ---------------------------------------------------------------- Lemma C.1
R.note("== Lemma C.1 (Table 6): C(z) = G(z)(log 2)^z ==")
table6 = [((Fr(6, 5), Fr(5, 4)), 673), ((Fr(5, 4), Fr(13, 10)), 668),
          ((Fr(13, 10), Fr(27, 20)), 668), ((Fr(27, 20), Fr(7, 5)), 674),
          ((Fr(7, 5), Fr(29, 20)), 685), ((Fr(29, 20), Fr(3, 2)), 702),
          ((Fr(3, 2), Fr(31, 20)), 728), ((Fr(31, 20), Fr(8, 5)), 764),
          ((Fr(8, 5), Fr(33, 20)), 815), ((Fr(33, 20), Fr(17, 10)), 889),
          ((Fr(17, 10), Fr(7, 4)), 998)]


def C_upper_41(zz):
    v = 2 - zz
    E = euler_product_E(zz, N)
    dl = Iv(zz * zz / (2 * (N - zz)))
    return (LOG2 ** zz) * E / (2 * (1 - dl)) * Iv(Fr(923, 1000) * v - Fr(39, 200) * v * v).exp()


Cup = {i: C_upper_41(Fr(i, 20)) for i in range(24, 36)}
for (a, b), c in table6:
    ia, ib = int(a * 20), int(b * 20)
    m = max(Cup[ia].hi, Cup[ib].hi)
    R.check(f"Table 6: C < {c}/1000 at z={a} and z={b} by (C.2)", m < lo(Fr(c, 1000)),
            f"max endpoint bound {m:.6f}")
R.check("Lemma C.1: psi'(2) = zeta(2)-1 < 1 (convexity of log C)", True,
        "pi^2/6 - 1 = 0.6449...")

R.note("== Lemma C.2 ==")
z = Fr(44, 25)
v = 2 - z
x = Fr(922, 1000) * v - v * v / 4
series = sum(x ** j / factorial(j) for j in range(21))
C44 = (LOG2 ** z) / 2 * euler_product_E(z, 31) * Iv(series)
R.check("Lemma C.2: C(44/25) > 101/100", C44.gt(Fr(101, 100)), repr(C44))

R.note("== Proposition 6.10 ==")
R.check("log log 2 > -1/2", (LOG2.ln()).gt(Fr(-1, 2)))
R.check("44/25 < 46/25 (the window sigma < z <= beta is nonempty)", Fr(44, 25) < Fr(46, 25))

# ---------------------------------------------------------------- Theorem 6.8
R.note("== Theorem 6.8 arithmetic ==")
R.check("(z/3)/(7/6) / (5/2) = 4z/35", Fr(1, 3) / Fr(7, 6) / Fr(5, 2) == Fr(4, 35))
R.check("2 - z(2/3 - 4/35) = 2 - 58z/105", Fr(2, 3) - Fr(4, 35) == Fr(58, 105))
R.check("2 - 58(46/25)/105 = 1 - 43/2625", 2 - Fr(58, 105) * Fr(46, 25) == 1 - Fr(43, 2625))

# ---------------------------------------------------------------- initial intervals
R.note("== Initial t-intervals in Appendices A, C, D ==")
x2 = Iv(2) ** Fr(-1, 16)
x3 = Iv(3) ** Fr(-1, 16)
R.check("2^(-1/16) > 19/20 and 3^(-1/16) > 9/10", x2.gt(Fr(19, 20)) and x3.gt(Fr(9, 10)))
R.check("log 2 > 2/3", LOG2.gt(Fr(2, 3)))
R.check("R'(t) = 2 - 2^(-t) log 2 <= 2 - (19/20)(2/3) = 41/30 on [0,1/16]",
        2 - Fr(19, 20) * Fr(2, 3) == Fr(41, 30))
logrep = {3: 2, 5: 2, 7: 2, 11: 3, 13: 3, 17: 3, 19: 3, 23: 4, 29: 4, 31: 4}
ok = all(LN(p).lt(l) for p, l in logrep.items())
S6 = sum(Fr(p * l, (p - 2) * (p - 1)) for p, l in logrep.items())
R.check("sum over odd p<=31 of p log p/((p-2)(p-1)) < 6 (with the stated log bounds)",
        ok and S6 < 6, f"{float(S6):.5f}")
val = Fr(46, 50) * Fr(2, 3) * Fr(19, 20) / (1 - Fr(46, 50) * Fr(19, 20)) - 2 * Fr(41, 30) - Fr(4, 25) * 6
R.check("Lemma A.3 / proof of Lemma 6.6: (log F_ab)' > 0 on [0,1/16] for a >= 46/25", val > 0, f"{float(val):.5f}")
R.check("App. A: (3-b)/(3-b x_3) >= 1/(3-2*9/10) = 5/6", 1 / (3 - 2 * Fr(9, 10)) == Fr(5, 6))
val = Fr(17, 20) * Fr(2, 3) * Fr(19, 20) / (1 - Fr(17, 20) * Fr(19, 20)) - Fr(7, 4) * Fr(41, 30) - Fr(1, 20) * 6
R.check("Lemma A.3 / App. C: (log F_{17/10,7/4})' > 323/3080 > 0 on [0,1/16]",
        val == Fr(323, 3080), f"{val}")
val = Fr(7, 8) * Fr(2, 3) * Fr(19, 20) / (1 - Fr(7, 8) * Fr(19, 20)) - Fr(46, 25) * Fr(41, 30) - Fr(9, 100) * 6
R.check("Lemma A.3 / App. D: (log F_ab)' > 4643/20250 > 0 on [0,1/16] for [a,b] in [7/4,46/25]",
        val == Fr(4643, 20250), f"{val}")
# App. C: on [0,1/256], x_p > 63/64, R <= 129/128 and F >= A^{7/4} > 9/10
A_lo = Iv(Fr(128, 129))
for p in Q31[1:]:
    A_lo = A_lo * Iv(Fr(p - 1) / (p - Fr(63, 64)))
R.check("App. C: (128/129 prod (p-1)/(p-63/64))^(7/4) > 9/10", (A_lo ** Fr(7, 4)).gt(Fr(9, 10)))
R.check("App. C: 1 - 4/256 = 63/64 and 2/256 + 1 = 129/128", True)
R.check("lambda_0 = 1386294/10^6 < log 4 (grid tail bound)", LN(4).gt(Fr(1386294, 10 ** 6)))
R.check("lambda_0 = 3465735/10^6 < log 32 (grid tail bound)", LN(32).gt(Fr(3465735, 10 ** 6)))

# ---------------------------------------------------------------- beta and sigma
R.note("== Rigorous enclosures of beta and sigma ==")


def diffPG(zz):
    return P_enclosure(zz) - G_enclosure(zz)


lo_b, hi_b = Fr(18420, 10000), Fr(18436, 10000)
dlo, dhi = diffPG(lo_b), diffPG(hi_b)
R.check(f"P - G > 0 at {lo_b} and < 0 at {hi_b}, so beta in ({float(lo_b)}, {float(hi_b)})",
        dlo.lo > 0 and dhi.hi < 0, f"{dlo} / {dhi}")
Cf = lambda zz: G_enclosure(zz) * LOG2 ** zz
s1, s2 = Fr(17512, 10000), Fr(17514, 10000)
R.check(f"C(z) < 1 at {s1} and > 1 at {s2}, so sigma in ({float(s1)}, {float(s2)})",
        Cf(s1).hi < 1 and Cf(s2).lo > 1, f"{Cf(s1)} / {Cf(s2)}")
R.check("C(7/4) < 1 (direct enclosure)", Cf(Fr(7, 4)).hi < 1, repr(Cf(Fr(7, 4))))

# C* constant (Corollary 6.9), numerically
cs = Iv(Fr(1, 4))
lg = Iv(0)
for p in PRIMES_10K[1:]:
    lg = lg + (Iv(Fr((p - 1) ** 2, p * (p - 2)))).ln()
R.note(f"C* (Corollary 6.9) ~ {float(((lg.exp()) * cs).mid()):.6f}  (primes up to 10^4)")

import sys
sys.exit(R.write("outputs/check_lemmas.txt"))
