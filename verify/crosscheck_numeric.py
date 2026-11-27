"""Independent floating-point cross-check (NOT a proof).

The certificates in check_*.py bound the ratios G(z)V_z(n)/w_z(n) from below
through the retained-factor functions of Appendix A.  This script instead
computes the ratios directly from their definitions,

    G(z) V_z(n) / w_z(n) = G(z) L^{z+1} int_0^oo e^{-Lt} / Z_z(1+t) dt,  L = log n,

with Z_z(s) = zeta(s)^z E_z(s), zeta by Euler-Maclaurin and E_z by a truncated
Euler product.  It also checks the von Mangoldt bound
    sum_q Lambda(q) q^{-1-t} <= log 2 / (2^t - 1)
quoted from Alexeev et al. on a grid of t, and recomputes beta and sigma.
Agreement with the certified statements is a consistency check on both.
Run time: about one minute.
"""
import math

NP = 20000
sieve = bytearray([1]) * (NP + 1)
sieve[0:2] = b"\x00\x00"
for i in range(2, int(NP ** 0.5) + 1):
    if sieve[i]:
        sieve[i * i::i] = bytearray(len(range(i * i, NP + 1, i)))
PR = [i for i in range(NP + 1) if sieve[i]]
EULER_GAMMA = 0.5772156649015329
BERN = [1 / 6, -1 / 30, 1 / 42, -1 / 30, 5 / 66, -691 / 2730]


def zeta_and_deriv(s, M=30):
    """zeta(s) and zeta'(s) for real s > 1 by Euler-Maclaurin."""
    z = sum(n ** -s for n in range(1, M)) + M ** (1 - s) / (s - 1) + 0.5 * M ** -s
    dz = -sum(math.log(n) * n ** -s for n in range(2, M))
    lM = math.log(M)
    dz += -lM * M ** (1 - s) / (s - 1) - M ** (1 - s) / (s - 1) ** 2 - 0.5 * lM * M ** -s
    poch = s
    for k, B in enumerate(BERN, 1):
        c = B / math.factorial(2 * k)
        term = poch * M ** (-s - 2 * k + 1)
        z += c * term
        # derivative of poch(s) * M^{-s-2k+1} (approximate via finite difference)
        h = 1e-6
        poch_h = 1.0
        for i in range(2 * k - 1):
            poch_h *= (s + h + i)
        dz += c * (poch_h * M ** (-(s + h) - 2 * k + 1) - term) / h
        poch *= (s + 2 * k - 1) * (s + 2 * k)
    return z, dz


def logE(z, s):
    return math.fsum(z * math.log1p(-p ** -s) - math.log1p(-z * p ** -s) for p in PR)


def G(z):
    return math.exp(logE(z, 1.0) - math.lgamma(1 + z))


def P(z):
    head = math.fsum(z / (p * math.log(p) ** z) for p in PR)
    return head + math.log(NP) ** -z     # tail ~ (log N)^{-z}


def omega(n):
    k, d = 0, 2
    while d * d <= n:
        while n % d == 0:
            n //= d
            k += 1
        d += 1
    return k + (n > 1)


class RatioTable:
    """Precompute 1/Z_z(1+t) on a quadrature grid t = s^2, then integrate."""

    def __init__(self, z, nodes=3000, smax=6.0):
        self.z = z
        self.G = G(z)
        self.pts = []
        for i in range(nodes):
            s = (i + 0.5) * smax / nodes
            t = s * s
            zt, _ = zeta_and_deriv(1 + t)
            invZ = math.exp(-z * math.log(zt) - logE(z, 1 + t))
            self.pts.append((t, invZ * 2 * s * smax / nodes, (3 - z) / (3 - z * 3 ** -t)))

    def ratio(self, n, cond3=False):
        L = math.log(n)
        tot = sum(math.exp(-L * t) * w * (c if cond3 else 1.0) for t, w, c in self.pts)
        return self.G * L ** (self.z + 1) * tot


print("== von Mangoldt bound  -zeta'/zeta(1+t) <= log2/(2^t-1) ==")
worst = min((math.log(2) / (2 ** t - 1)) - (-(lambda zd: zd[1] / zd[0])(zeta_and_deriv(1 + t)))
            for t in [0.01 * 1.1 ** i for i in range(80)])
print(f"   min over grid of (RHS - LHS) = {worst:.4e}  ->", "ok" if worst > 0 else "VIOLATED")

print("== crossing point and sigma (float) ==")


def bisect(f, a, b):
    for _ in range(50):
        m = (a + b) / 2
        if f(a) * f(m) <= 0:
            b = m
        else:
            a = m
    return a


beta = bisect(lambda z: P(z) - G(z), 1.84, 1.85)
sigma = bisect(lambda z: G(z) * math.log(2) ** z - 1, 1.75, 1.76)
print(f"   beta  ~ {beta:.6f}   (P(beta) ~ {P(beta):.5f})")
print(f"   sigma ~ {sigma:.6f}")

print("== Lemma 6.6 (z >= 46/25): G V/w > 1 (n>=4), G W3/w > 1/2 (n>=4, 3 not | n) ==")
for z in [1.84, 1.86, 1.9, 1.95, 1.99]:
    T = RatioTable(z)
    r1 = min(T.ratio(n) for n in [4, 5, 7, 8, 16, 64, 10 ** 3, 10 ** 6])
    r2 = min(T.ratio(n, True) for n in [4, 5, 7, 8, 16, 64, 10 ** 3, 10 ** 6])
    print(f"   z={z}: min GV/w = {r1:.4f}, min GW3/w = {r2:.4f}",
          "ok" if r1 > 1 and r2 > 0.5 else "VIOLATED")

print("== Lemma 6.4 (7/4 <= z <= 46/25) ==")
for z in [1.75, 1.78, 1.81, 1.83, 1.835, 1.84]:
    T = RatioTable(z)
    r32 = min(T.ratio(n) for n in [32, 33, 64, 100, 10 ** 3, 10 ** 6])
    line = f"   z={z}: min_(n>=32) GV/w = {r32:.4f}"
    if z >= 1.83:
        k = 19 / 40 if z <= 1.835 else 97 / 200
        r4 = min(T.ratio(n) for n in [4, 5, 7, 16, 100])
        rc = min(T.ratio(n, True) for n in [4, 5, 7, 16, 100])
        line += f", min_(n>=4) GV/w = {r4:.4f}, min GW3/w = {rc:.4f} (k = {k})"
    if z <= 1.83:
        err = sum(max(0.0, (z ** omega(n) / (n * math.log(n) ** z)) * (1 - T.ratio(n)))
                  for n in range(3, 32))
        line += f", G + err = {T.G + err:.4f} vs P - 1/100 = {P(z) - 0.01:.4f}"
    print(line)

print("== Lemma 6.1 (6/5 <= z <= 7/4): w(2)V(m)/w(2m) > 1.001 ==")
for z in [1.2, 1.4, 1.6, 1.7, 1.75]:
    T = RatioTable(z)
    C = T.G * math.log(2) ** z
    vals = [T.ratio(m) / C * (1 + math.log(2) / math.log(m)) ** z for m in [2, 3, 4, 8, 31, 32, 10 ** 3, 10 ** 8]]
    print(f"   z={z}: min ratio over sampled m and the limit m->oo = {min(vals + [1 / C]):.4f}",
          "ok" if min(vals + [1 / C]) > 1.001 else "VIOLATED")
