"""Rigorous lower bound for C^+(A) from an explicit test function
        G(x) = p(x^2) exp(-c x^2),   p in Q[y] of degree N,  c in Q,
using exact rational data, Arb's rigorous complex root isolation (arb_fmpz_poly_complex_roots, via python-flint)
and Arb ball arithmetic for closed-form integrals.

  ||G||_1      = 2 sum_i |int_{x_i}^{x_{i+1}} G|,  x_i = positive real zeros of G (all simple, all isolated),
  Ghat(t)      = sqrt(pi/c) Q(sigma) e^{-sigma},  sigma = pi^2 t^2 / c,  Q in Q[sigma],
  int_t^inf Ghat = b_0 erfc(u)/2 + e^{-sigma} u R(sigma)/sqrt(pi),  u = sqrt(sigma),  R in Q[sigma],
  int_x^inf G    = alpha * sqrt(pi/c)/2 * erfc(sqrt(c) x) + e^{-c x^2} x S(x^2),   S in Q[y], alpha in Q.

J(G) = ( G(0) - A int_{|t|>1} (Ghat)_+ dt ) / ||G||_1  is enclosed in an Arb ball; since C^+(A) is the supremum of J
over even real continuous integrable G, any certified lower bound for J(G) is a lower bound for C^+(A).

Usage: verify_primal.py certificate_primal.json [precision in bits, default 12000]
The certificate holds A, c, the rational coefficients b (ascending, p(y) = sum b[m] y^m) and the two claims
  J_lower   (claim: J(G) > J_lower)       and       C97_upper   (claim: 1/J(G) < C97_upper).
Both claims are tested with certified Arb comparisons; the script prints RESULT: PASS only if both hold.

The functions real_roots_exact, horner and certify are unchanged from the version that was audited; only this
header and the entry point below (JSON input, certified comparisons instead of printed rounded decimals) are new.
"""
import sys, json, time
from fractions import Fraction as Fr
import flint
from flint import fmpq, fmpz, fmpz_poly, fmpq_poly, arb

def to_fmpq(fr): return fmpq(fr.numerator, fr.denominator)
def arb_q(fr): return arb(fmpq(fr.numerator, fr.denominator))

def real_roots_exact(coefs):
    """coefs: list of Fraction (ascending). Returns (list of arb enclosures of ALL real roots, sorted), all certified simple."""
    P = fmpq_poly([to_fmpq(x) for x in coefs])
    Pz = fmpz_poly([int(v) for v in P.numer().coeffs()]) if hasattr(P, 'numer') else None
    rts = Pz.complex_roots()
    assert sum(m for _, m in rts) == Pz.degree(), "root isolation did not return all roots"
    assert all(m == 1 for _, m in rts), "multiple root"
    re = []
    for r, m in rts:
        if r.imag == 0:               # Arb returns an exactly-zero imaginary part for real roots
            re.append(r.real)
        else:
            assert not r.imag.contains(0), "cannot separate a root from the real axis"
    re.sort(key=lambda v: float(v.mid()))
    for u, v in zip(re[:-1], re[1:]): assert u < v
    return re

def horner(coefs_arb, x):
    s = arb(0)
    for cf in reversed(coefs_arb): s = s*x + cf
    return s

def certify(b, c_fr, A_fr, verbose=True):
    N = len(b)-1
    c = arb_q(c_fr); A = arb_q(A_fr)
    assert b[0] > 0
    # ---------- x side
    ry = [r for r in real_roots_exact(b) if r > 0]
    allr = real_roots_exact(b)
    assert all((r > 0) or (r < 0) for r in allr), "root not separated from 0"
    K = len(ry)
    xs = [r.sqrt() for r in ry]
    # alpha = sum_m b_m (2m-1)!!/(2c)^m ; S(y) coefficients
    df = [Fr(1)]                                    # (2m-1)!!, m=0 -> 1
    for m in range(1, N+1): df.append(df[-1]*(2*m-1))
    twoc = 2*c_fr
    alpha = sum(b[m]*df[m]/twoc**m for m in range(N+1))
    S = []
    for i in range(1, N+1):
        S.append(sum(b[m]*df[m]/(df[i]*twoc**(m-i+1)) for m in range(i, N+1)))
    S_arb = [arb_q(v) for v in S]
    spc = (arb.pi()/c).sqrt()
    def tailG(x, y):                                 # int_x^inf G
        return arb_q(alpha)*spc/2*(c.sqrt()*x).erfc() + (-c*y).exp()*x*horner(S_arb, y)
    I0 = arb_q(alpha)*spc/2                          # int_0^inf G
    # ||G||_1 = 2 [ int_0^inf G - 2 sum_k (-1)^{k-1} int_{x_k}^inf G ]   (sign + on (0,x_1), alternating; all zeros simple)
    M = I0
    for k, (x, y) in enumerate(zip(xs, ry)):
        M = M - 2*(1 if k % 2 == 0 else -1)*tailG(x, y)
    M = 2*M
    # ---------- t side: Q(sigma) = sum_m b_m (-1)^m (4c)^-m H_{2m}(sqrt(sigma))
    fc = [Fr(1)]
    for n in range(1, 2*N+2): fc.append(fc[-1]*n)
    fourc = 4*c_fr
    Q = [Fr(0)]*(N+1); R = [Fr(0)]*N
    for m in range(N+1):
        f = b[m]*(-1)**m/fourc**m
        for l in range(m+1):                         # H_{2m}(u) = sum_l (2m)! (-1)^{m-l} 4^l /((m-l)! (2l)!) u^{2l}
            Q[l] += f*fc[2*m]*(-1)**(m-l)*4**l/(fc[m-l]*fc[2*l])
        if m >= 1:
            for j in range(m):                       # H_{2m-1}(u)/u = sum_j (2m-1)! (-1)^j 2^{2m-1-2j} /(j! (2m-1-2j)!) sigma^{m-1-j}
                R[m-1-j] += f*fc[2*m-1]*(-1)**j*2**(2*m-1-2*j)/(fc[j]*fc[2*m-1-2*j])
    rs_all = real_roots_exact(Q)
    sig1 = arb.pi()**2/c
    rs = []
    for r in rs_all:
        if r > sig1: rs.append(r)
        else: assert r < sig1, "root of Q not separated from sigma(t=1)"
    Kp = len(rs)
    R_arb = [arb_q(v) for v in R]; Q_arb = [arb_q(v) for v in Q]
    spi = arb.pi().sqrt()
    def tailF(sig):                                  # int_t^inf Ghat dt
        u = sig.sqrt()
        return arb_q(b[0])*u.erfc()/2 + (-sig).exp()*u*horner(R_arb, sig)/spi
    Q1 = horner(Q_arb, sig1)
    assert (Q1 > 0) or (Q1 < 0)
    pos = bool(Q1 > 0)
    edges = [sig1] + rs
    T = arb(0)
    for i, e in enumerate(edges):
        if pos:
            T = T + tailF(e) - (tailF(edges[i+1]) if i+1 < len(edges) else arb(0))
        pos = not pos
    T = 2*T
    Num = arb_q(b[0]) - A*T
    J = Num/M
    ts = [(r*c).sqrt()/arb.pi() for r in rs]
    if verbose:
        print(f"N={N}, c={c_fr}, A={A_fr}, prec={flint.ctx.prec} bits")
        print(f"zeros of G in x>0: {K};   sign changes of Ghat in t>1: {Kp};  Ghat(1) {'>' if Q1 > 0 else '<'} 0")
        print("||G||_1 in", M.str(40)); print("T = int_{|t|>1} (Ghat)_+ in", T.str(40)); print("G(0) =", float(b[0]))
        print("J(G) in", J.str(50))
    return J, xs, ts, M, T

if __name__ == "__main__":
    path = sys.argv[1]; prec = int(sys.argv[2]) if len(sys.argv) > 2 else 12000
    d = json.load(open(path))
    b = [Fr(s) for s in d['b']]; c_fr = Fr(d['c']); A_fr = Fr(d['A'])
    assert len(b) == int(d['N']) + 1
    flint.ctx.prec = prec
    t0 = time.time()
    J, xs, ts, M, T = certify(b, c_fr, A_fr)
    jl = arb(d['J_lower']); cu = arb(d['C97_upper'])       # decimal strings -> balls containing the exact decimals
    ok1 = bool(J > jl); ok2 = bool(1/J < cu)                # certified comparisons (True only if proved)
    print("claim 1:  J(G) > %s : %s   (J - claim in %s)" % (d['J_lower'], "PROVED" if ok1 else "NOT PROVED", (J - jl).str(10)))
    print("claim 2:  1/J(G) < %s : %s   (claim - 1/J in %s)" % (d['C97_upper'], "PROVED" if ok2 else "NOT PROVED", (cu - 1/J).str(10)))
    print("RESULT: %s   (%.0fs)" % ("PASS" if (ok1 and ok2) else "FAIL", time.time() - t0))
    if ok1 and ok2:
        print("Hence C^+(%s) > %s%s" % (A_fr, d['J_lower'], (" and C_97 = 1/C^+(4) < " + d['C97_upper']) if A_fr == 4 else ""))
    sys.exit(0 if (ok1 and ok2) else 1)
