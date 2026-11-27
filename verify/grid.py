"""Grid certificates for the integral comparisons (Appendices A, C, D).

Two constructions are implemented.

signed_integral(...)  -- the one-sign-change minorant of Lemma A.1 for
    F_{a,b}(t) - k   or   J_{a,b}(t) - k,
  integrated against the weight base^{-t} t^b.  Returns a certified lower
  bound for the integral and the location of the sign change.

inverse_zeta_lower(...) -- certified lower bounds r_j <= 1/Z_b(1+t_j) on the
  grid t_j = j/512 (inequality (C.5)), and the resulting lower bounds for
  int_0^oo n^{-t} / Z_b(1+t) dt.
"""
from common import *
from fractions import Fraction as Fr


def _d(q):
    return dec_exact(q)


def signed_integral(a, b, base, k, kind="F", t_start=Fr(1, 16), M=2048, Tmax=12):
    """Certified lower bound for int_0^oo base^{-t} t^b phi(t) dt.

    phi = 0 on [0, t_start]; on each later grid cell [t_j, t_{j+1}] phi equals a
    certified lower bound c_j for X - k (X = F_{a,b} or J_{a,b}) until the first
    negative c_j, and min(c_j, 0) afterwards; phi = -k beyond Tmax.
    Returns (lower_bound, sign_change_t).
    """
    a, b, k = Fr(a), Fr(b), Fr(k)
    da, db = _d(a), _d(b)
    k_hi = hi(k)
    primes = Q31
    keys = sorted(set(primes) | {base})
    step = {p: (Iv(p) ** Fr(-1, M)) for p in keys}
    x = {p: Iv(1) for p in keys}           # enclosure of p^{-t_j}
    j0 = int(t_start * M)
    total = ZERO
    flipped = False
    cutoff = None
    inv_M = Iv(Fr(1, M))
    pa = {p: UP.subtract(Decimal(p), da) for p in primes}   # p - a (exact)
    three_minus_b = DN.subtract(Decimal(3), db)
    for j in range(M * Tmax):
        x1 = {p: x[p] * step[p] for p in keys}
        if j >= j0:
            t0, t1 = Fr(j, M), Fr(j + 1, M)
            # lower bound for the retained factor A(t) on the cell (A decreasing)
            Rhi = UP.add(hi(2 * t1), x1[2].hi)
            A = DN.divide(ONE, Rhi)
            for p in primes[1:]:
                A = DN.multiply(A, DN.divide(Decimal(p - 1), UP.subtract(Decimal(p), x1[p].lo)))
            Ab = pow_lo(A, db)
            Qm = ONE
            for p in primes:
                Qm = DN.multiply(Qm, DN.divide(DN.subtract(Decimal(p), UP.multiply(da, x[p].hi)), pa[p]))
            X = DN.multiply(Ab, Qm)
            if kind == "J":
                X = DN.multiply(X, DN.divide(three_minus_b, UP.subtract(Decimal(3), DN.multiply(db, x1[3].lo))))
            c = DN.subtract(X, k_hi)
            if c < 0 and not flipped:
                flipped = True
                cutoff = t0
            if not flipped:
                # nonnegative coefficient: use the lower mass bound
                tb = pow_lo(lo(t0), db) if t0 > 0 else ZERO
                mass = DN.multiply(DN.multiply(inv_M.lo, x1[base].lo), tb)
                total = DN.add(total, DN.multiply(c, mass))
            elif c < 0:
                tb = pow_hi(hi(t1), db)
                mass = UP.multiply(UP.multiply(inv_M.hi, x[base].hi), tb)
                total = DN.add(total, DN.multiply(c, mass))
        x = x1
    # tail beyond Tmax: phi = -k, |t^b| <= t^2 since b <= 2 and t >= 1
    l0 = LN(base).lo
    T = Decimal(Tmax)
    tail = UP.add(UP.add(UP.divide(T * T, l0), UP.divide(2 * T, UP.multiply(l0, l0))),
                  UP.divide(Decimal(2), UP.multiply(UP.multiply(l0, l0), l0)))
    tail = UP.multiply(UP.multiply(k_hi, x[base].hi), tail)
    total = DN.subtract(total, tail)
    return total, cutoff


def inverse_zeta_lower(b, M=512, Tmax=12):
    """Return list r[j] (j = 0..M*Tmax-1) with r[j] <= 1/Z_b(1+j/M); r[0] = 0.

    Uses (C.5): 1/Z_b(1+t) >= (1-delta_b) B(t)^{-b} prod_{p<=31} (1-b p^{-1-t})/(1-p^{-1-t})^b,
    B(t) = sum_{n<=32} n^{-1-t} + 32^{-t}/t,  delta_b = b^2/(2(31-b)).
    """
    b = Fr(b)
    db = _d(b)
    delta = Iv(b * b / (2 * (31 - b)))
    one_minus_delta = (1 - delta).lo
    ns = list(range(1, 33))
    step = {n: Iv(n) ** Fr(-1, M) for n in ns}
    x = {n: Iv(1) for n in ns}
    r = [ZERO]
    for j in range(1, M * Tmax):
        x = {n: x[n] * step[n] for n in ns}          # n^{-t_j}
        t = Fr(j, M)
        Bhi = ZERO
        for n in ns:
            Bhi = UP.add(Bhi, UP.divide(x[n].hi, Decimal(n)))
        Bhi = UP.add(Bhi, UP.divide(x[32].hi, lo(t)))
        val = DN.multiply(one_minus_delta, exp_lo(DN.multiply(-db, ln_hi(Bhi))))
        for p in Q31:
            num = DN.subtract(ONE, UP.multiply(db, UP.divide(x[p].hi, Decimal(p))))
            den = pow_hi(UP.subtract(ONE, DN.divide(x[p].lo, Decimal(p))), db)
            val = DN.multiply(val, DN.divide(num, den))
        r.append(val)
    return r


def mellin_lower(r, n, M=512):
    """Lower bound for int_0^oo n^{-t}/Z_b(1+t) dt from the r_j (1/Z_b increasing)."""
    step = Iv(n) ** Fr(-1, M)
    x = Iv(1) * step              # n^{-t_1}
    s = ZERO
    for j in range(1, len(r)):
        x = x * step              # n^{-t_{j+1}}
        s = DN.add(s, DN.multiply(x.lo, r[j]))
    return DN.divide(s, Decimal(M))
