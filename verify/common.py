"""Rigorous directed-rounding arithmetic shared by the verification scripts.

Every real number that is not an exact rational is carried as a pair
(lower, upper) of Python ``Decimal`` values.  Lower endpoints are computed in a
context that rounds toward -infinity, upper endpoints in a context that rounds
toward +infinity.  The transcendental functions ``ln`` and ``exp`` of the
``decimal`` module are correctly rounded (error at most half a unit in the last
place), so their results are widened by two units in the last place.  All
inequalities that the scripts report as verified are therefore proved, not
merely observed numerically.

Only the Python standard library is used.
"""
from decimal import Decimal, Context, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction
import math

PREC = 40
DN = Context(prec=PREC, rounding=ROUND_FLOOR)     # rounds down
UP = Context(prec=PREC, rounding=ROUND_CEILING)   # rounds up
NE = Context(prec=PREC)                           # for correctly rounded ln/exp

ZERO = Decimal(0)
ONE = Decimal(1)


def dec_exact(q):
    """Decimal equal to the rational q; raises if q has no terminating expansion."""
    q = Fraction(q)
    d = DN.divide(Decimal(q.numerator), Decimal(q.denominator))
    if Fraction(d) != q:
        raise ValueError(f"{q} is not exactly representable")
    return d


def lo(q):
    q = Fraction(q)
    return DN.divide(Decimal(q.numerator), Decimal(q.denominator))


def hi(q):
    q = Fraction(q)
    return UP.divide(Decimal(q.numerator), Decimal(q.denominator))


def _down(x, k=2):
    for _ in range(k):
        x = DN.next_minus(x)
    return x


def _up(x, k=2):
    for _ in range(k):
        x = UP.next_plus(x)
    return x


def ln_lo(x):
    assert x > 0
    return _down(NE.ln(x))


def ln_hi(x):
    assert x > 0
    return _up(NE.ln(x))


def exp_lo(x):
    return _down(NE.exp(x))


def exp_hi(x):
    return _up(NE.exp(x))


def pow_lo(x, y):
    """Lower bound for x**y with x > 0 and y >= 0 (Decimal or exact)."""
    if x == 1:
        return ONE
    l = ln_lo(x) if True else None
    # y >= 0: y*ln x is increasing in ln x
    return exp_lo(DN.multiply(y, l))


def pow_hi(x, y):
    """Upper bound for x**y with x > 0 and y >= 0."""
    if x == 1:
        return ONE
    return exp_hi(UP.multiply(y, ln_hi(x)))


class Iv:
    """Closed interval [lo, hi] with outward rounding."""
    __slots__ = ("lo", "hi")

    def __init__(self, a, b=None):
        if b is None:
            if isinstance(a, Iv):
                a, b = a.lo, a.hi
            elif isinstance(a, (int, Fraction)):
                a, b = lo(a), hi(a)
            else:
                b = a
        self.lo, self.hi = Decimal(a), Decimal(b)
        assert self.lo <= self.hi, (self.lo, self.hi)

    @staticmethod
    def c(x):
        return x if isinstance(x, Iv) else Iv(x)

    def __add__(s, o):
        o = Iv.c(o)
        return Iv(DN.add(s.lo, o.lo), UP.add(s.hi, o.hi))
    __radd__ = __add__

    def __neg__(s):
        return Iv(-s.hi, -s.lo)

    def __sub__(s, o):
        o = Iv.c(o)
        return Iv(DN.subtract(s.lo, o.hi), UP.subtract(s.hi, o.lo))

    def __rsub__(s, o):
        return Iv.c(o) - s

    def __mul__(s, o):
        o = Iv.c(o)
        ps = [(s.lo, o.lo), (s.lo, o.hi), (s.hi, o.lo), (s.hi, o.hi)]
        return Iv(min(DN.multiply(a, b) for a, b in ps),
                  max(UP.multiply(a, b) for a, b in ps))
    __rmul__ = __mul__

    def inv(s):
        assert s.lo > 0 or s.hi < 0, "division by interval containing 0"
        return Iv(DN.divide(ONE, s.hi), UP.divide(ONE, s.lo))

    def __truediv__(s, o):
        return s * Iv.c(o).inv()

    def __rtruediv__(s, o):
        return Iv.c(o) * s.inv()

    def ln(s):
        return Iv(ln_lo(s.lo), ln_hi(s.hi))

    def exp(s):
        return Iv(exp_lo(s.lo), exp_hi(s.hi))

    def __pow__(s, y):
        """s**y for s > 0 and real (interval) exponent y."""
        return (Iv.c(y) * s.ln()).exp()

    def gt(s, q):   # certified s > q
        return s.lo > Iv.c(q).hi

    def lt(s, q):   # certified s < q
        return s.hi < Iv.c(q).lo

    def mid(s):
        return float((s.lo + s.hi) / 2)

    def __repr__(s):
        return f"[{s.lo:.12e}, {s.hi:.12e}]"


def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i in range(n + 1) if sieve[i]]


PRIMES_10K = primes_upto(10000)
Q31 = [p for p in PRIMES_10K if p <= 31]


def big_omega(n):
    k, d = 0, 2
    while d * d <= n:
        while n % d == 0:
            n //= d
            k += 1
        d += 1
    return k + (n > 1)


_LN_CACHE = {}


def LN(n):
    """Interval enclosure of log n for a positive integer n."""
    if n not in _LN_CACHE:
        _LN_CACHE[n] = Iv(Decimal(n)).ln()
    return _LN_CACHE[n]


LOG2 = LN(2)

# pi to 50 digits (only used for the Stirling constant log(2*pi)/2)
PI = Iv(Decimal("3.14159265358979323846264338327950288419716939937510"),
        Decimal("3.14159265358979323846264338327950288419716939937511"))

# Bernoulli numbers B_2, B_4, ..., B_20
_BERN = [Fraction(1, 6), Fraction(-1, 30), Fraction(1, 42), Fraction(-1, 30),
         Fraction(5, 66), Fraction(-691, 2730), Fraction(7, 6),
         Fraction(-3617, 510), Fraction(43867, 798), Fraction(-174611, 330)]


def log_gamma(x):
    """Rigorous enclosure of log Gamma(x) for x > 0 (x an Iv or rational).

    Shift to x+20 and use Stirling's series with 8 terms; for real argument the
    remainder is bounded by the first omitted term in absolute value.
    """
    x = Iv.c(x)
    shift = 20
    acc = Iv(0)
    for k in range(shift):
        acc = acc + (x + k).ln()
    y = x + shift
    s = (y - Fraction(1, 2)) * y.ln() - y + (2 * PI).ln() * Fraction(1, 2)
    K = 8
    for k in range(1, K + 1):
        B = _BERN[k - 1]
        s = s + Iv(B / (2 * k * (2 * k - 1))) / (y ** (2 * k - 1))
    B = _BERN[K]
    err = (Iv(abs(B) / ((2 * K + 2) * (2 * K + 1))) / (y ** (2 * K + 1))).hi
    s = Iv(DN.subtract(s.lo, err), UP.add(s.hi, err))
    return s - acc


def euler_product_E(z, N, primes=PRIMES_10K):
    """Enclosure of E_N(z) = prod_{p<=N} (1-1/p)^z / (1-z/p)."""
    z = Iv.c(z)
    lg = Iv(0)
    for p in primes:
        if p > N:
            break
        lg = lg + z * (Iv(Fraction(p - 1, p))).ln() - (1 - z / p).ln()
    return lg.exp()


def G_enclosure(z, N=10000):
    """Rigorous enclosure of G(z) for 1 <= z < 2 (uses the tail bound
    0 <= log(Gamma(1+z)G(z)/E_N(z)) <= z^2/(2(N-z)))."""
    z = Iv.c(z)
    E = euler_product_E(z, N)
    delta = (z * z) / (2 * (N - z))
    logG = E.ln() - log_gamma(z + 1)
    return Iv(exp_lo(logG.lo), exp_hi(UP.add(logG.hi, delta.hi)))


def prime_sum_head(z, N=10000):
    """Enclosure of sum_{p<=N} z/(p (log p)^z)."""
    z = Iv.c(z)
    s = Iv(0)
    for p in PRIMES_10K:
        if p > N:
            break
        s = s + z / (p * LN(p) ** z)
    return s


RS_UPPER = Fraction(62753, 50000)   # pi(x) < 1.25506 x/log x  (x > 1)


def prime_sum_tail_upper(z, N=10000):
    """Upper bound (B.2) for sum_{p>N} z/(p (log p)^z), via Rosser-Schoenfeld."""
    z = Iv.c(z)
    piN = sum(1 for p in PRIMES_10K if p <= N)
    L = LN(N)
    val = -(z * piN) / (N * L ** z) + Iv(RS_UPPER) * (L ** (-z) + (z * z) / (z + 1) * L ** (-(z + 1)))
    return val.hi


def prime_sum_tail_lower(z, N=10000):
    """Lower bound using pi(x) > x/log x (x >= 17, Rosser-Schoenfeld (3.5))."""
    z = Iv.c(z)
    piN = sum(1 for p in PRIMES_10K if p <= N)
    L = LN(N)
    val = -(z * piN) / (N * L ** z) + (L ** (-z) + (z * z) / (z + 1) * L ** (-(z + 1)))
    return val.lo


def P_enclosure(z, N=10000):
    head = prime_sum_head(z, N)
    return Iv(DN.add(head.lo, max(ZERO, prime_sum_tail_lower(z, N))),
              UP.add(head.hi, prime_sum_tail_upper(z, N)))


class Report:
    """Collects verified statements and writes a plain-text certificate log."""

    def __init__(self, name):
        self.name = name
        self.lines = []
        self.failures = 0

    def check(self, label, ok, detail=""):
        status = "PASS" if ok else "FAIL"
        if not ok:
            self.failures += 1
        line = f"[{status}] {label}" + (f"  ({detail})" if detail else "")
        print(line, flush=True)
        self.lines.append(line)
        return ok

    def note(self, text):
        print(text, flush=True)
        self.lines.append(text)

    def write(self, path):
        with open(path, "w") as f:
            f.write(f"# {self.name}\n")
            f.write("\n".join(self.lines) + "\n")
            f.write(f"\nfailures: {self.failures}\n")
        return self.failures
