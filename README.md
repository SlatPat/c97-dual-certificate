# C97: certified bounds for the reciprocal Fourier extremal constant at A = 4

Malek Abdulla, 6 December 2026.

C97 is entry 97 of Terence Tao's optimization-constants list (`constants/97a.md` in
github.com/teorth/optimizationproblems): C97 = 1/C⁺(4), where, for A = 4,

    C⁺(A) = sup over G ≠ 0 (even, real, continuous, in L¹(ℝ)) of
            ( G(0) − A ∫_{|t|>1} (Ĝ(t))₊ dt ) / ‖G‖₁ ,      Ĝ(t) = ∫ G(y) e^{−2πiyt} dy

(Carneiro, Milinovich and Soundararajan, *Fourier optimization and prime gaps*, Comment. Math. Helv. 94 (2019),
eq. (1.3)).

This repository holds three computer-assisted certificates:

| | statement | directory | checker runtime |
|---|---|---|---|
| lower bound, compact dual | C97 ≥ 25000000/29375729 = 0.8510427094… | repository root (section 3 below) | a few minutes on 8 cores |
| **lower bound, dual with sine tails** | **C97 ≥ 25000000000/29375438809 = 0.8510511166…** | `dual-tail/` | about 3 seconds |
| **upper bound, primal** | **C97 < 0.85105111965443898551934756** | `primal/` | about 3 minutes |

Together:

    0.851051116633  ≤  C97  <  0.851051119655          (window 3.0 × 10⁻⁹)

equivalently 1.175017548189161957726835168605 < C⁺(4) < 1.17501755236.

Status of all three: computer-assisted, exact rationals plus Arb ball arithmetic (python-flint). Not peer
reviewed. Not formalized in a proof assistant. See "Provenance, audits and AI use" at the end of sections 1–2.

## 1. Lower bound with sine tails (`dual-tail/`)

**Claim.** C⁺(4) < B = 29375438809/25000000000 = 1.17501755236, hence C97 ≥ 1/B = 0.85105111663355…

**The dual function.** ψ is

- 1 on [0, 1];
- piecewise linear through 1021 rational knots on [1, 16];
- for t > 16, ψ(t) = Σ_{k=1}^{12} a_k sin(2π y_k t)/(π t), with rational a_k, y_k

and even. The tail is bounded but not integrable; each term contributes an exact jump of height a_k to the
transform at x = ±y_k. (How the y_k were chosen is described under "Numerical observations" below; the proof
does not depend on it.)

**Lemma used** (proved in `dual-tail/proof_note.txt`, section 1): if ψ is even, ψ = 1 a.e. on (−1,1),
1 − A ≤ ψ ≤ 1 a.e., ψ ∈ L¹ + L², and its Fourier transform h is essentially bounded, then C⁺(A) ≤ ‖h‖_∞.
This extends the integrable case of section 3 by a Gaussian regularisation and Plancherel.

**What the checker proves.** `verify_c97_tail_arb.py` checks the range conditions exactly (−3 ≤ p_j ≤ 1 at the
knots, Σ|a_k| ≤ 3T for the tail) and proves ess sup |h| < B: an explicit tail bound for x ≥ 48, and for
0 ≤ x ≤ 48 degree-30 Taylor cells cut at the jump points, with the sine-integral terms expanded by Arb's
series at exact centres. It also reports a rigorous lower bound for the sup:

    1.17501755235409 < ess sup |h| < 1.1750175523541

so B is the true sup rounded up at the 11th decimal (margin 5.9 × 10⁻¹²).

    pip install python-flint
    cd dual-tail
    python verify_c97_tail_arb.py certificate_tail.json                          # PASS
    python verify_c97_tail_arb.py certificate_tail.json --B 1.17501755235409     # must FAIL
    python controls.py certificate_tail.json                                     # 20 perturbed certificates

`proof_note.txt` has the lemma, the closed form of h, every bound used, the controls and what is not verified.
`logs_oldcert/` shows this checker reproducing the sup of the section-3 certificate (1.1750291577).

SHA-256 of `dual-tail/certificate_tail.json`: `d073703f51daf1f6a90ca7416bea5f70765575a29e5119bd32e4e9b3f8d789f5`
SHA-256 of `dual-tail/verify_c97_tail_arb.py`: `c51ccdcb5c8f0157f4880938efc10c4b4b60661f9f5b32592d9bea6fcb1cef6a`

**Audit.** A separate AI agent, instructed to find a flaw, re-proved the lemma, re-derived the closed form
(Parseval test from the definition of ψ alone: agreement 10⁻²⁸), compared all Taylor coefficients at 19 cells
with series-free jets, and bounded the sup by a different method (order-9 point jets plus a global bound on the
10th derivative, 4229 cells): |h| ≤ 1.175017552354144329 on [0, 48]. Its own value of the sup is
1.175017552354091393… at x = 0.0562681932140934. It found no flaw. No person outside this project has replayed it.

## 2. Upper bound from an explicit function (`primal/`)

**Claim.** For G(x) = p(x²) e^{−9x²/5}, with p the degree-290 polynomial with rational coefficients in
`primal/certificate_primal.json` (p(0) = 1),

    J(G) = ( G(0) − 4 ∫_{|t|>1} (Ĝ)₊ ) / ‖G‖₁  >  1.175017548189161957726835168605,

hence C⁺(4) > 1.175017548189161957726835168605 and C97 < 0.85105111965443898551934756.
The previous record was C97 < 0.851051124384193 (F. Malko, 2026).

**How it is checked.** Everything is exact or enclosed: Ĝ(t) = √(π/c)·Q(σ)e^{−σ}, σ = π²t²/c, with Q a rational
polynomial; all real roots of p and of Q are isolated rigorously and shown simple (145 sign changes of G on
x > 0, 145 sign changes of Ĝ on t > 1, Ĝ(1) > 0); ‖G‖₁ and ∫(Ĝ)₊ are sums of closed-form antiderivatives
(polynomial × Gaussian + erfc) evaluated on the root enclosures in 12000-bit ball arithmetic. The result is

    J(G) ∈ 1.17501754818916195772683516860522083932589565903… ± 1.1 × 10⁻⁵⁰ .

    pip install python-flint
    cd primal
    python verify_primal.py certificate_primal.json      # Arb root isolation; prints RESULT: PASS
    python independent_eval.py certificate_primal.json   # independent route, see below

`verify_primal.py` tests the two claims with certified ball comparisons. `independent_eval.py` was written by the
auditing agent before it read the first checker: its own Descartes/Vincent–Collins–Akritas root isolation in
exact integer arithmetic, a Laguerre-form transform and a recurrence-derived antiderivative. It reproduces J to
more than 50 digits. Outputs are in `primal/logs/`.

SHA-256 of `primal/certificate_primal.json`: `c501c3bfee1429aba754e494f5ae14b8b8c2847c975c3f63e0f93b093ec6f56e`
SHA-256 of `primal/verify_primal.py`: `56bc1dbe05bcd5d6d21554bd56dd920a8740ff2fa124470a0aa7454f8fa1bd71`

**Audit.** The auditing agent confirmed the formulas line by line, ran controls (functions with hand-computable J
match to 30 digits; a perturbed certificate gives the predicted lower value; an exact double root makes the checker
refuse) and found one defect in the original output, since fixed: a 40-digit "certified" decimal was printed
rounded to nearest instead of down. The claims above are stated to 30 digits and tested by ball comparison, with
margins 2.2 × 10⁻³¹ and 2.4 × 10⁻²⁷. No person outside this project has replayed it.

### Provenance, audits and AI use (sections 1 and 2)

- The functions, the checkers and the write-ups were produced by AI coding agents (Claude, Anthropic) working
  for Malek Abdulla. Each certificate was then attacked by a separate AI agent that had not written it.
- Sections 1 and 2 were reviewed by Malek Abdulla on 6 December 2026. They have not been replayed or reviewed by anyone else.
- The dual lemma goes back to Blanquer Robles (step functions) and J. Linge (piecewise-linear ψ); the
  compact part of the checker descends from the one in section 3.
- The proofs rest on the correctness of FLINT/Arb and python-flint and of the short checkers in this repository.

### Numerical observations (not certified, not used in any proof)

The following guided the search. None of it is claimed as a result here, and the certificates above stand or fall
without it.

- The primal function of section 2 was obtained by solving the optimality conditions of the problem in a
  truncated basis of even Hermite functions (Newton iteration, continuation in the degree).
- That computation suggests C⁺(4) ≈ 1.17501754818916195773. This is a converged floating-point estimate, not a bound.
- Near-optimal dual functions computed numerically have transforms that look like a square wave of height
  ±C⁺(4), jumping at the sign changes of the near-optimal primal function. The frequencies y_k of section 1 were
  placed at the first twelve of those sign changes (0.6629263, 1.1308196, 1.5867003, …) so that the transform can
  jump exactly; a compactly supported dual function, as in section 3, can only approximate the jumps.

## 3. First dual certificate (compact support)

This is the certificate cited in pull request #566 to the list (pinned commit `50db0f6`). It is kept unchanged.

**Claim.** C⁺(4) ≤ 29375729/25000000 = 1.17502916, hence

    C97 = 1 / C⁺(4)  ≥  25000000/29375729  =  0.8510427094…

Malek Abdulla, 6 December 2026.

Status: computer-assisted, checked with exact rationals and Arb ball arithmetic. Not peer reviewed.
Not formalized in a proof assistant. See "Provenance and AI use" below.

### The constant

Entry 97 of Terence Tao's optimization-constants list
(`constants/97a.md` in github.com/teorth/optimizationproblems). For A = 4,

    C⁺(A) = sup over G ≠ 0 (even, real, continuous, in L¹(ℝ)) of
            ( G(0) − A ∫_{|t|>1} (Ĝ(t))₊ dt ) / ‖G‖₁ ,      Ĝ(t) = ∫ G(y) e^{−2πiyt} dy,

from Carneiro, Milinovich and Soundararajan, *Fourier optimization and prime gaps*,
Comment. Math. Helv. 94 (2019), eq. (1.3). The listed constant is C97 = 1/C⁺(4).

| | value | source |
|---|---|---|
| lower bound | 1/1.18430 = 0.8443806… | Blanquer Robles 2026, Theorem 4 |
| lower bound | 10000/11753 = 0.8508465923… | J. Linge, 5 Dec 2026 |
| lower bound | 2500000/2938049 = 0.8509048011… | K. Feng, 6 Dec 2026 |
| **lower bound, this repository** | **25000000/29375729 = 0.8510427094…** | `certificate.json` |
| upper bound | 0.851051124384193 | F. Malko 2026 |

The gap between this certificate and Malko's upper bound is about 8.4 × 10⁻⁶. Sections 1 and 2 supersede both numbers.

### The argument

This is the dual argument of Blanquer Robles (Theorem 4), in the piecewise-linear form used by Linge.

**Lemma.** Let A ≥ 1 and let ψ be even, real and integrable, with ψ(t) = 1 for |t| ≤ 1 and
1 − A ≤ ψ(t) ≤ 1 for |t| > 1. Put h(x) = ∫ ψ(t) e^{2πixt} dt. Then C⁺(A) ≤ sup_x |h(x)|.

*Proof.* Let G be admissible with ∫_{|t|>1} (Ĝ)₊ finite (otherwise the numerator is −∞).
For |t| > 1, (1 − ψ)Ĝ ≤ A(Ĝ)₊: if Ĝ ≥ 0 this uses ψ ≥ 1 − A, and if Ĝ < 0 it uses ψ ≤ 1.
For |t| ≤ 1, ψ = 1. With g_ε(t) = exp(−πεt²), so 0 < g_ε ≤ 1,

    ∫ Ĝ g_ε  ≤  ∫ ψ Ĝ g_ε  +  A ∫_{|t|>1} (Ĝ)₊ .

By Fubini, ∫ ψ g_ε Ĝ = ∫ G(y) (h ∗ W_ε)(y) dy, where W_ε is the Gaussian probability density with
Fourier transform g_ε; so the right-hand integral is at most sup|h| · ‖G‖₁. Since G is continuous and
integrable, ∫ Ĝ g_ε → G(0) as ε → 0. Hence G(0) − A ∫_{|t|>1} (Ĝ)₊ ≤ sup|h| · ‖G‖₁. ∎

### The certificate

`certificate.json` (A = 4) defines an even function ψ:

- ψ = 1 on [0, 1];
- on (1, T], ψ is piecewise linear through the 7487 points (t_j, p_j), with t_0 = 1 and
  T = t_7486 = 511.890625; all t_j and p_j are rationals given in the file, and every p_j lies in [−3, 1];
- ψ = 0 for t > T.

The knots are not equally spaced: the spacing is 63/10240 on [1, 4615/1024], 63/5120 up to 64,
63/512 from 32831/512 to 8191/64, and 63/256 from there to T, with one extra knot at 64 + 10⁻⁶.
The values p_j have denominators dividing 10¹⁰.

ψ jumps at t = 1 (from 1 to p_0 = −3) and at t = T. The lemma needs ψ only to be integrable, with its
constraints holding almost everywhere, so the jumps are harmless; the closed form below accounts for them.

The file also records the claimed bound B = 29375729/25000000.

SHA-256 of `certificate.json`: `584fe63586243da003def3f82c0ddb6b7704a0bdab7ec561542ba0d5149488b6`

### What the checker proves

`verify_c97_arb.py` proves sup over all real x of |h(x)| < B, using exact rational arithmetic for the
certificate data and Arb ball arithmetic (python-flint, 256 bits) for everything else.

Closed form (integration by parts), with w = 2πx > 0, s_j the slope on [t_j, t_{j+1}], s_{−1} = s_n = 0
and κ_j = s_{j−1} − s_j:

    h(x) = (2/w) [ (1 − p_0) sin w + p_n sin(wT) ] + (2/w²) Σ_j κ_j cos(w t_j).

1. **Range.** 1 − A ≤ p_j ≤ 1 for every j, checked exactly. Linear interpolation keeps ψ in [−3, 1].
2. **Tail, x ≥ 48.** |h| ≤ (2/w)(|1 − p_0| + |p_n|) + (2/w²) Σ|κ_j|, which is decreasing in w.
   At x = 48 this is 1.0675… < B.
3. **Compact range, 0 ≤ x ≤ 48.** The interval is covered by 25,741 cells of rational radius
   r = 3/(2 · (22/7) · T). On each cell the degree-30 Taylor polynomial of h at the centre is computed
   with Arb power-series arithmetic. The remainder is bounded by (2πr)³¹/31! · ν, where
   ν ≥ 2 ∫₀^∞ |ψ(t)| t³¹ dt is computed exactly; it is at most 5.5 × 10⁻²³. The polynomial is then
   bounded on the cell by adaptive bisection using |P(s)| ≤ |P(s₀)| + η|P′(s₀)| + (η²/2) max|P″|.
   A cell passes only if the upper end of the resulting ball is below B.

The maximum of |h| is about 1.1750291577, at x ≈ 1.1346429. The checker passes with B = 1.17502916 and,
as it should, fails if B is lowered to 1.1750291576.

### Reproducing

Requires Python 3 and `python-flint`.

    pip install python-flint
    for k in 0 1 2 3 4 5 6 7; do python verify_c97_arb.py certificate.json $k 8 & done; wait

Each of the eight parts prints `PART k/8 RESULT: PASS`. The claim is proved only when all eight parts,
numbered 0 to 7, pass for the same certificate file; together they cover all cells. On an 8-core laptop
this takes a few minutes. Running `python verify_c97_arb.py certificate.json` does the whole
check in one process.

`crosscheck_float.py` is a separate, non-rigorous check that uses a different closed form in
double precision (requires NumPy).

`logs/` holds the output of the eight parts for this certificate.

SHA-256 of `verify_c97_arb.py`: `21dc9342eda482b648da114e32da9fd333e27b4d9b89d25d1e1d1b8b0dd31092`

### Provenance and AI use

- The function ψ was obtained by starting from the certificate in
  [J. Linge's repository](https://github.com/Jacklinge12/c97-fourier-lower-bound) (5121 knots on [1, 64]),
  refining the knots, extending the support to about 512, and re-optimizing with a linear program.
  It is a refinement of that construction, not an independent one.
- The search, the checker and this write-up were produced by AI coding agents (Claude, Anthropic)
  working for Malek Abdulla, who reviewed the write-up.
- The lemma is the one stated and proved by Blanquer Robles and restated by Linge; it was re-derived
  here and no gap was found.

### Caveats

- The proof relies on the correctness of Arb / python-flint and of the 140-line checker.
- Nobody outside this project has replayed it yet. Within the project, a separate AI agent audited the
  lemma, the checker and the certificate, recomputed the maximum by two other methods (a Bessel-form
  closed formula and direct quadrature at 50 digits), and found no error.
- The upper bound it is compared with (Malko) is itself marked as minimally verified upstream.
