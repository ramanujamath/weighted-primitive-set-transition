"""Appendix C / Lemma 6.1: the even-part comparison on [6/5, 7/4].

(a) m >= 32: for each of the eleven intervals of Table 6 certify (C.3),
    int_0^oo 32^{-t} t^b phi(t) dt > 1/1000, with k_{a,b} = c_{a,b} + 1/1000.
(b) 2 <= m <= 31: certify that the lower bound in (C.4) exceeds 11/10.
Run time: a few minutes.
"""
from grid import *
import sys

R = Report("Appendix C: even-part comparison (Lemma 6.1)")
table6 = [((Fr(6, 5), Fr(5, 4)), 673), ((Fr(5, 4), Fr(13, 10)), 668),
          ((Fr(13, 10), Fr(27, 20)), 668), ((Fr(27, 20), Fr(7, 5)), 674),
          ((Fr(7, 5), Fr(29, 20)), 685), ((Fr(29, 20), Fr(3, 2)), 702),
          ((Fr(3, 2), Fr(31, 20)), 728), ((Fr(31, 20), Fr(8, 5)), 764),
          ((Fr(8, 5), Fr(33, 20)), 815), ((Fr(33, 20), Fr(17, 10)), 889),
          ((Fr(17, 10), Fr(7, 4)), 998)]
R.check("intervals cover [6/5, 7/4]", table6[0][0][0] == Fr(6, 5) and table6[-1][0][1] == Fr(7, 4))
for (a, b), c in table6:
    k = Fr(c, 1000) + Fr(1, 1000)
    start = Fr(1, 16) if (a, b) == (Fr(17, 10), Fr(7, 4)) else Fr(1, 256)
    if start == Fr(1, 256):
        R.check(f"[{a},{b}]: k = {k} < 9/10 (so phi = 0 is valid on [0,1/256])", k < Fr(9, 10))
    I, cut = signed_integral(a, b, 32, k, "F", t_start=start)
    R.check(f"[{a},{b}] (C.3): integral > 1/1000", I > hi(Fr(1, 1000)),
            f"lower bound {I:.6f}; sign change at {cut}")
    R.check(f"[{a},{b}]: k_ab = {k} < 1 and 1 + 1/(1000 c_ab) > 1001/1000", k < 1)

# (b) small m
c_lo = LOG2.lo
c_hi = LOG2.hi
for (a, b), c in table6:
    r = inverse_zeta_lower(b)
    worst = None
    for m in range(2, 32):
        I = mellin_lower(r, m)
        L = LN(m)
        pref = (L.lo, pow_lo(DN.add(ONE, DN.divide(L.lo, c_hi)), dec_exact(a)))
        val = DN.multiply(DN.multiply(pref[0], pref[1]), I)
        worst = val if worst is None or val < worst else worst
        if not val > hi(Fr(11, 10)):
            R.check(f"[{a},{b}] m={m}: bound (C.4) > 11/10", False, f"{val:.5f}")
    R.check(f"[{a},{b}]: (C.4) > 11/10 for all 2 <= m <= 31", worst > hi(Fr(11, 10)),
            f"smallest lower bound {worst:.5f}")
sys.exit(R.write("outputs/check_appendix_C.txt"))
