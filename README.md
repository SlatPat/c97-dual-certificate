# C97: a sharper lower bound for the reciprocal Fourier extremal constant at A = 4

**Claim.** C⁺(4) ≤ 29375729/25000000 = 1.17502916, hence

    C97 = 1 / C⁺(4)  ≥  25000000/29375729  =  0.8510427094…

Malek Abdulla, 6 December 2026.

Status: computer-assisted, checked with exact rationals and Arb ball arithmetic. Not peer reviewed.
Not formalized in a proof assistant. See "Provenance and AI use" below.

## The constant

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
| lower bound (open PR #564 upstream) | 2500000/2938049 = 0.8509048011… | K. Feng, 6 Dec 2026 |
| **lower bound, this repository** | **25000000/29375729 = 0.8510427094…** | `certificate.json` |
| upper bound | 0.851051124384193 | F. Malko 2026 |

The remaining gap to Malko's upper bound is about 8.4 × 10⁻⁶.

## The argument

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

## The certificate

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

## What the checker proves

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

## Reproducing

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

## Provenance and AI use

- The function ψ was obtained by starting from the certificate in
  [J. Linge's repository](https://github.com/Jacklinge12/c97-fourier-lower-bound) (5121 knots on [1, 64]),
  refining the knots, extending the support to about 512, and re-optimizing with a linear program.
  It is a refinement of that construction, not an independent one.
- The search, the checker and this write-up were produced by AI coding agents (Claude, Anthropic)
  working for Malek Abdulla, who reviewed the write-up.
- The lemma is the one stated and proved by Blanquer Robles and restated by Linge; it was re-derived
  here and no gap was found.

## Caveats

- The proof relies on the correctness of Arb / python-flint and of the 140-line checker.
- Nobody outside this project has replayed it yet. Within the project, a separate AI agent audited the
  lemma, the checker and the certificate, recomputed the maximum by two other methods (a Bessel-form
  closed formula and direct quadrature at 50 digits), and found no error.
- The upper bound it is compared with (Malko) is itself marked as minimally verified upstream.
