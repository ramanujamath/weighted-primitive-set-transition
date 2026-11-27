"""Appendix A / Lemma 6.6: the comparisons on the transition window [46/25, 2).

For each interval [a,b] of Table 5 certify
    int_0^oo 4^{-t} t^b phi_F(t) dt > (table value)   (k_F = 1)
    int_0^oo 4^{-t} t^b phi_J(t) dt > (table value)   (k_J = 1/2)
and record the sign-change locations.  Run time: about one minute.
"""
from grid import *
import sys

R = Report("Appendix A: Table 5 (transition window)")
table5 = [
    (Fr(46, 25), Fr(369, 200), Fr(923, 512), Fr(3207, 2048), Fr(4, 100), Fr(1, 1000)),
    (Fr(369, 200), Fr(37, 20), Fr(3785, 2048), Fr(1635, 1024), Fr(6, 100), Fr(8, 1000)),
    (Fr(37, 20), Fr(93, 50), Fr(1919, 1024), Fr(1647, 1024), Fr(7, 100), Fr(11, 1000)),
    (Fr(93, 50), Fr(47, 25), Fr(1977, 1024), Fr(837, 512), Fr(9, 100), Fr(17, 1000)),
    (Fr(47, 25), Fr(191, 100), Fr(4327, 2048), Fr(1793, 1024), Fr(18, 100), Fr(47, 1000)),
    (Fr(191, 100), Fr(2), Fr(2329, 1024), Fr(1837, 1024), Fr(29, 100), Fr(60, 1000)),
]
R.check("intervals cover [46/25, 2)", table5[0][0] == Fr(46, 25) and table5[-1][1] == 2 and
        all(table5[i][1] == table5[i + 1][0] for i in range(len(table5) - 1)))
for a, b, cutF, cutJ, vF, vJ in table5:
    IF, cF = signed_integral(a, b, 4, 1, "F")
    IJ, cJ = signed_integral(a, b, 4, Fr(1, 2), "J")
    R.check(f"[{a},{b}] F: integral > {vF}", IF > hi(vF),
            f"lower bound {IF:.6f}; sign change at {cF} (paper {cutF})")
    R.check(f"[{a},{b}] J: integral > {vJ}", IJ > hi(vJ),
            f"lower bound {IJ:.6f}; sign change at {cJ} (paper {cutJ})")
    if cF != cutF or cJ != cutJ:
        R.note(f"   note: sign-change location differs from the paper's table")
sys.exit(R.write("outputs/check_appendix_A.txt"))
