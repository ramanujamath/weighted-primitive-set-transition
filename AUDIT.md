# Audit of "A unique transition in weighted primitive-set sums"

Audited: version 1 as submitted to *Acta Math. Hungar.* (7 Nov 2026, 33 pp.).
Audit date: 27 Nov 2026.

## Verdict

No mathematical error was found. Every step of every proof was re-derived by
hand, and every numerical claim (all seven tables, every displayed rational
constant, every grid certificate) was reproduced by independent code in
[`verify/`](verify). All **153 certified checks pass**, and the sign-change
locations of the 17 grid certificates tabulated in the paper (Tables 5 and 7)
agree with it **exactly**.

The one point a referee is likely to press on is an external dependency
(Finding 1). The rest of this report lists that dependency, the tight
numerical margins, and the presentation problems that the rewrite fixes.

## How the audit was done

1. **Proofs.** Each lemma and theorem was checked line by line: the
   normalisations of the flow (Lemma 3.3, Theorem 3.5), the invariance
   computations (Theorems 4.1 and 4.4), the coupling in Lemma 5.2, the
   compactness and upper-semicontinuity arguments (Theorems 5.1 and 5.3), and
   the case analysis of Section 6.
2. **Certified numerics.** Every inequality the proof needs was re-proved with
   outward-rounded interval arithmetic (40 significant digits, directed
   rounding, correctly rounded `ln`/`exp` widened by 2 ulp) or with exact
   rationals. Only the Python standard library is used. The original programs
   named in v1 (`verify_phase_window.py`, `verify_even_extension.py`,
   `verify_transition.py`) were not available, so the certificates were
   reimplemented from the description in the paper. They use different
   arithmetic, which makes this an independent check.
3. **Independent floating-point cross-check.** `crosscheck_numeric.py`
   computes the ratios `G(z)V_z(n)/w_z(n)` directly from their definition (zeta
   by Euler–Maclaurin, a truncated Euler product, and quadrature). This
   bypasses the retained-factor lower bound of Appendix A altogether. It
   agrees with every certified statement. For example, the conditional ratio
   at z = 46/25, n = 4 is 0.524 against the required 1/2.

## Findings

### 1. External inputs that could not be checked here (medium)

The proof relies on these results from the literature. They could not be
checked against the sources in this session, which had no network access.

| Where used (new numbering) | Input | Status |
|---|---|---|
| Lemma 5.7, Theorem 6.2 | Kucheriaviy [1, Thm 4A]: for odd q and 1 ≤ z < 2, every primitive subset of the integers with least prime factor q has weight ≤ w_z(q) | Taken as stated |
| Lemma 5.7 (uniqueness) | "The explicit constants in [1, Prop. 5 and proof of Thm 4A] are strictly less than 1", giving a deficit η_z(q) > 0 | **Not quoted precisely in the paper.** Recommend stating the exact inequality used, with its constant, so that a reader can check it without reconstructing [1]'s proof |
| Theorem 5.1 | Kucheriaviy [1, Thm 3]: U is locally bounded on (0,2) | Taken as stated |
| (1.1) | Kucheriaviy [1, Thm 2]: layer sums tend to G(z) | Taken as stated |
| (2.3) | Alexeev et al. [2, Lemma 3.2]: Σ Λ(q)q^{-1-t} ≤ log 2/(2^t − 1) | Checked numerically on a grid of 80 values of t in [0.01, 20]; holds |

Recommendation: in Lemma 5.7, quote the precise statement from [1] that gives
the strict deficit. Ideally also give a self-contained bound for η_z(q). This
is the only place where uniqueness of the maximizer, and with it the
"unattained above β" statement, rests on an unquoted constant.

### 2. Numerical claims: all reproduced

| Claim | Paper | Certified value |
|---|---|---|
| Lemma 3.4: S_{6/5} | < 3/2 | rational bound 1.49440 |
| Table 3 (6 entries) | exact rationals | identical |
| Lemma 6.7: G(46/25) < 1369/500 | 2.738 | upper bound 2.737772 |
| Lemma 6.7: Σ_{p≤10⁴} w(p) at 46/25 | > 2.738 | 2.739195 |
| Lemma 6.7: P(37/20) < 139/50 | 2.78 | upper bound 2.776266 |
| Lemma 6.7: G(37/20) > 139/50 | 2.78 | lower bound 2.785015 |
| Table 6, last row | C < 0.998 on [17/10, 7/4] | endpoint bound 0.997334 |
| Lemma C.2 | C(44/25) > 1.01 | 1.017242 |
| Table 5 (12 integrals) | strict lower bounds | all exceeded; sign changes identical |
| (C.3), 11 intervals | > 1/1000 | smallest 0.001072 (on [17/10, 7/4]) |
| (C.4) small m | > 11/10 | smallest 1.14658 |
| Table 7 (5 integrals) | > 0 | all positive; sign changes identical |
| Lemma 6.4(2), 11 intervals | margin > 1/100 | smallest 0.011385 (on [731/400, 183/100]) |
| (6.6) | > 1/200 | 0.070276 and 0.008674 |
| (6.7) | > 1/50 | 0.029441 and 0.034645 |

Rigorous enclosures that the paper does not state:

- β ∈ (1.8420, 1.8436); numerically β ≈ 1.84285, with P(β) ≈ 2.7608.
- σ ∈ (1.7512, 1.7514).
- z₀ ≈ 1.346 (Remark 4.2). C* ≈ 0.3787 (Corollary 6.9).

**Tight margins worth knowing about.** These are all proved, but a change in
any constant would matter:

- Table 6, last row: 0.99733 against 0.998.
- (C.3) on [17/10, 7/4]: 0.00107 against 0.001.
- Lemma 6.4(2), last interval: 0.0114 against 0.01.
- Table 5, J on the first interval: 0.00151 against 0.001.
- 1/Γ(1+46/25) = 0.580220 against 1161/2000 = 0.5805.

The constant 1001/1000 in Lemma 6.1 cannot be improved much near z = 7/4,
because the ratio tends to 1/C(7/4) ≈ 1.0035 as m → ∞.

### 3. Small gaps in v1, closed in the rewrite

- **v1 Appendix A, the bound for R on a grid cell.** It uses the value at the
  right endpoint, 2t_{j+1} + 2^{-t_{j+1}}. This is valid only because R is
  increasing, which v1 does not say. The rewrite now says it.
- **v1 Lemma B.1, the bound for γ.** The source has a garbled formula,
  "γ > 100 −1 − log 101", where γ > H₁₀₀ − log 101 is intended. The rewrite
  uses the two-sided classical bound instead and verifies it.
- **v1 Theorem 2.2 and equations (10), (19), (23).** The flow-summation
  argument is repeated four times with small variations. The rewrite states
  it once (Lemma 2.1 and Corollary 2.2) and cites it.
- **v1 Lemma 3.5, equation (14).** The step from the generating function to
  the difference equation is compressed. The rewrite states the identity for
  bounded test functions explicitly.
- **v1 Proposition 5.10.** It uses 44/25 < β implicitly. The rewrite states
  it and the code checks it.

### 4. Notation clashes in v1, fixed in the rewrite

| Symbol in v1 | Meanings in v1 | Rewrite |
|---|---|---|
| c | (log 2)/2 in §2; log 2 in App. C–D; lower bound c₀ for log 4 | c₀ = (log 2)/2; λ = log 2; λ₀ |
| x_p | log p / log 2 in §2; p^{-t} in App. A | ℓ_p; x_p(t) |
| h | h(x) in Thm 2.5; h_{z,B}; grid size h | Δ(x); h_{z,B}; M |
| k | layer index; thresholds in Table 4 | k; τ |
| A(t) | retained factor, but A also denotes sets | Φ(t) |
| J | compact interval; a majorant in Thm 4.3 | J; Ψ |
| T | transition rule; horizon 12; sets T_j | T; t_max; S_j |
| C | C(z); the Rosser–Schoenfeld constant; C_θ | C(z); c_RS; K_θ |
| ℓ(S) | lcm | lcm S |
| L, 𝓛 | log n; von Mangoldt series; L_q | L; 𝓛(t); 𝒮_q |
| g± | bounds for G | g^± (unchanged), now defined in one place |

### 5. Presentation

The v1 text is correct but dense. The rewrite:

- defines every object before its first use: primitive set, Ω, layers 𝒩_k,
  avoidance probability κ, local convergence, transition rule, incoming mass,
  invariant weight, divisor closure, and the terms "recovery sequence" and
  "Erdős z-strong";
- replaces jargon with plain statements ("least upper semicontinuous
  majorant" is first explained in words, "variational relaxation" is no longer
  used, and "prime-absorbing flow" is defined);
- adds an outline of the proof and a short introduction to each section;
- describes the certification method exactly as the accompanying code
  implements it (Appendix A.1, A.5).

## Numbering: v1 → rewrite

Sections 2–5 of v1 become Sections 3–6, and the numbers inside them are
unchanged (for example v1 Lemma 5.4 is now Lemma 6.4). The new Section 2
(divisibility flows) contains Lemma 2.1 and Corollary 2.2. Lemmas A.1, B.1,
C.1, C.2 and Tables 1–7 keep their numbers. Lemma A.3 and Corollary A.2 are
new; they state the near-origin estimate and the certificate principle that
v1 used inline three times. Equation numbers now carry section prefixes. The
certificate inequalities map as follows:

- v1 (35) → (A.1)
- v1 (36) → (B.2)
- v1 (38), (39) → (B.3), (B.4)
- v1 (40) → (C.1)
- v1 (41) → (C.2)
- v1 (42) → (C.3)
- v1 (43) → (C.4)
- v1 (44) → (C.5)
- v1 (30)–(33) → (6.4)–(6.7)
