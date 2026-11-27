# A unique transition in weighted primitive-set sums


Paper, verification code, and audit for the manuscript *A unique transition in
weighted primitive-set sums* (submitted to *Acta Math. Hungar.*).

## The result

A set of integers greater than 1 is *primitive* if no member divides another.
For 0 < z < 2 put

    w_z(n) = z^Ω(n) / (n (log n)^z),      U(z) = sup over primitive A of Σ_{a∈A} w_z(a),

where Ω(n) counts prime factors with multiplicity. Two natural candidates are
the primes, with value P(z) = Σ_p w_z(p), and the sets of integers with exactly
k prime factors, whose values tend to

    G(z) = Γ(1+z)^{-1} Π_p (1-1/p)^z / (1-z/p)      (k → ∞).

**Theorem.** U(z) = max{P(z), G(z)} on (0, 2). The two branches cross exactly
once, at β ∈ (46/25, 37/20), with β ≈ 1.84285. For z ≤ β the primes are the
unique maximizer. For z > β the supremum is not attained, and every maximizing
sequence converges locally to the empty set. U is real analytic except for a
corner at β.

The case z = 1 is the Erdős primitive-set conjecture (Lichtman). The result
answers Kucheriaviy's question on the continuity of U and proves his
conjecture U = P on (0, 1]. In fact U = P holds on (0, β].

## Repository layout

| Path | Contents |
|---|---|
| [`paper/main.pdf`](paper/main.pdf) | The manuscript (rewritten version) |
| `paper/*.tex` | LaTeX source, one file per section |
| [`verify/`](verify) | Verification programs (Python standard library only) |
| `verify/outputs/` | Logs from the last full run |
| [`AUDIT.md`](AUDIT.md) | Audit report: findings, margins, and the v1 → rewrite numbering map |

## Verifying the numerical inequalities

Every numerical inequality used in the proof is checked by exact rational
arithmetic or by outward-rounded interval arithmetic (40 significant digits,
directed rounding). A reported `PASS` is a proof of that inequality.

```bash
cd verify
python3 run_all.py        # about 4 minutes; exits nonzero on any failure
```

| Script | What it certifies | Time |
|---|---|---|
| `check_lemmas.py` | Tables 2, 3, 6; Lemmas 3.4, 6.7, B.1, C.1, C.2; Theorem 3.5 and 6.8 constants; the near-origin estimates (Lemma A.3); enclosures of β and σ | ~3 s |
| `check_appendix_A.py` | Table 5: the 12 signed integrals for Lemma 6.6 (the transition window [46/25, 2)) | ~1 min |
| `check_appendix_C.py` | Lemma 6.1: the eleven integrals (C.3) for m ≥ 32, and (C.4) for 2 ≤ m ≤ 31 | ~1.5 min |
| `check_appendix_D.py` | Lemma 6.4: Table 7, the finite error sums on 11 intervals, and (6.6)–(6.7) | ~1 min |
| `crosscheck_numeric.py` | Floating-point evaluation of the ratios straight from their definitions (independent of Appendix A; **not** a proof) | ~25 s |

Shared code: `common.py` (interval arithmetic, rigorous log-Gamma, Euler
products, prime sums) and `grid.py` (the grid minorants of Appendix A.5 and
the lower bounds (C.5) for 1/Z_b).

Result of the last run: **153 / 153 checks pass**. The sign changes in Tables 5
and 7 are reproduced exactly.

## Building the paper

```bash
cd paper
latexmk -pdf main.tex
```

## References

1. P. Kucheriaviy, *Erdős inequality for primitive sets*, arXiv:2406.05896;
   J. Number Theory 280 (2026), 113–152.
2. B. Alexeev, K. Barreto, Y. Li, J. D. Lichtman, L. Price, J. I. Shah, Q. Tang,
   T. Tao, *Primitive sets and von Mangoldt chains: Erdős Problem #1196 and
   beyond*, arXiv:2605.00301.
3. J. D. Lichtman, *A proof of the Erdős primitive set conjecture*,
   Forum Math. Pi 11 (2023), e18.
4. J. B. Rosser, L. Schoenfeld, *Approximate formulas for some functions of
   prime numbers*, Illinois J. Math. 6 (1962), 64–94.
