# Independent evaluator of J(G), G = p(x^2) exp(-c x^2), from JSON certificate only.
# Route: exact rationals; own Descartes/VCA real-root isolation (exact integer arithmetic);
# closed-form antiderivatives (poly*Gaussian + erf) evaluated in Arb balls.
import json, sys, time
from fractions import Fraction
from flint import fmpz, fmpq, fmpz_poly, fmpq_poly, arb, arb_poly, ctx

PREC = int(sys.argv[2]) if len(sys.argv) > 2 else 6000
REFBITS = int(sys.argv[3]) if len(sys.argv) > 3 else 1200
ctx.prec = PREC

def load(path):
    d = json.load(open(path))
    c = Fraction(d['c']); A = Fraction(d['A'])
    b = [Fraction(s) for s in d['b']]
    return c, A, b, d

def to_fmpq(fr): return fmpq(fr.numerator, fr.denominator)

def hat_poly(b, c):
    """q(s) with Ghat(t) = sqrt(pi/c) exp(-s) q(s), s = pi^2 t^2/c.
    q = sum_k b_k k! c^-k L_k^{(-1/2)}(s)."""
    N = len(b) - 1
    q = [Fraction(0)] * (N + 1)
    fact = Fraction(1); cpow = Fraction(1)
    for k in range(N + 1):
        if k > 0:
            fact *= k; cpow /= c
        w = b[k] * fact * cpow
        # L_k^{(a)}(s) = sum_i (-1)^i binom(k+a, k-i) s^i / i!, a=-1/2
        # compute coefficients l_i iteratively: l_k = (-1)^k/k!; ratio l_{i}/l_{i+1}
        # l_i = (-1)^i/i! * prod_{j=1}^{k-i} (a+i+j)/j
        # start at i=k: l_k = (-1)^k / k!
        l = Fraction((-1) ** k, 1) / fact
        q[k] += w * l
        for i in range(k - 1, -1, -1):
            # l_i = l_{i+1} * (-1) * (i+1) * (a+i+1)/(k-i)   with a=-1/2
            l = -l * (i + 1) * Fraction(2 * i + 1, 2) / (k - i)
            q[i] += w * l
    return q

def laguerre_direct(k, a, i):
    # independent formula for coefficient of s^i in L_k^{(a)}: (-1)^i/i! * binom(k+a,k-i)
    from math import factorial
    m = k - i
    num = Fraction(1)
    for j in range(1, m + 1):
        num *= (Fraction(k) + a - m + j) / j
    return Fraction((-1) ** i, factorial(i)) * num

def antideriv(P, a):
    """P list of Fractions (poly in y=x^2); f(x)=P(x^2)exp(-a x^2).
    Returns (r, kappa) with d/dx[ x*Rt(x^2) e^{-a x^2} ] + kappa e^{-a x^2} = f, Rt = sum r_j y^j."""
    N = len(P) - 1
    r = [Fraction(0)] * (N + 1)  # r[N] = 0
    for k in range(N, 0, -1):
        r[k - 1] = ((2 * k + 1) * r[k] - P[k]) / (2 * a)
    kappa = P[0] - r[0]
    # verify identity exactly: (2k+1) r_k - 2a r_{k-1} = P_k
    for k in range(1, N + 1):
        assert (2 * k + 1) * r[k] - 2 * a * r[k - 1] == P[k]
    return r[:N], kappa

# ---------- Descartes / VCA isolation on (0, inf) ----------
def variations(coefs):
    v = 0; last = 0
    for x in coefs:
        s = (x > 0) - (x < 0)
        if s != 0:
            if last != 0 and s != last: v += 1
            last = s
    return v

SHIFT = fmpz_poly([1, 1])
def taylor1(P):  # P(x+1)
    return P(SHIFT)

def descartes01(P):
    """number-of-variations bound for roots of P in (0,1)"""
    co = [int(x) for x in P.coeffs()]
    R = fmpz_poly(co[::-1])
    return variations([int(x) for x in taylor1(R).coeffs()])

def isolate_pos(Pfr):
    """Pfr: list of Fractions. Returns list of (lo, hi) Fractions, open intervals each containing exactly
    one root (counted with multiplicity), covering ALL positive real roots. Exact."""
    from math import lcm
    L = 1
    for x in Pfr: L = lcm(L, x.denominator)
    ints = [int(x * L) for x in Pfr]
    n = len(ints) - 1
    assert ints[n] != 0 and ints[0] != 0
    # root bound: all roots |z| < 2*max |a_{n-k}/a_n|^{1/k}  (Fujiwara) -> power of two
    B = 1
    while True:
        ok = all(abs(ints[n - k]) * 2 ** k <= abs(ints[n]) * B ** k for k in range(1, n + 1))
        if ok: break
        B *= 2
    # P(Bx): roots in (0,1)  [|roots| <= 2*max(...)^(1/k) <= B]  (strict: add factor 2)
    B *= 2
    P0 = fmpz_poly([ints[k] * B ** k for k in range(n + 1)])
    out = []
    stack = [(P0, 0, 0)]  # poly on (k/2^d, (k+1)/2^d) * B
    nodes = 0; maxd = 0
    while stack:
        P, k, d = stack.pop()
        nodes += 1; maxd = max(maxd, d)
        v = descartes01(P)
        if v == 0: continue
        if v == 1:
            out.append((Fraction(k, 2 ** d) * B, Fraction(k + 1, 2 ** d) * B)); continue
        co = [int(x) for x in P.coeffs()]
        m = len(co) - 1
        left = fmpz_poly([co[i] << (m - i) for i in range(m + 1)])  # 2^m P(x/2)
        right = taylor1(left)
        if int(right.coeffs()[0]) == 0:
            raise RuntimeError("root exactly at a dyadic midpoint; rescale")
        stack.append((left, 2 * k, d + 1)); stack.append((right, 2 * k + 1, d + 1))
    out.sort()
    return out, B, nodes, maxd

def sign_at(ap, x):
    """certified sign of poly (arb_poly) at Fraction x; raises if undetermined"""
    v = ap(arb(to_fmpq(x)))
    if v > 0: return 1
    if v < 0: return -1
    raise RuntimeError("sign undetermined at prec %d" % ctx.prec)

def refine(Pfr, ivs, bits):
    P = fmpq_poly([to_fmpq(x) for x in Pfr])
    ap = arb_poly(P)
    res = []
    for lo, hi in ivs:
        slo = sign_at(ap, lo) if lo > 0 else (1 if Pfr[0] > 0 else -1)
        shi = sign_at(ap, hi)
        assert slo * shi == -1, "no sign change across isolating interval?"
        target = Fraction(1, 2 ** bits)
        while hi - lo > target * max(hi, 1):
            mid = (lo + hi) / 2
            try:
                sm = sign_at(ap, mid)
            except RuntimeError:
                mid = (2 * lo + hi) / 3 + (hi - lo) / 1048573
                sm = sign_at(ap, mid)
            if sm == slo: lo = mid
            else: hi = mid
        res.append((lo, hi, slo))
    return res

def ball(lo, hi):
    m = arb(to_fmpq((lo + hi) / 2)); r = arb(to_fmpq((hi - lo) / 2))
    return m + arb(0, 1) * r   # [m - r, m + r] (outward rounded)

def make_F(P, a):
    """returns function F(y_ball) = antiderivative in x=sqrt(y) of P(x^2)e^{-a x^2}, with F(0)=0,
    and Finf = F(+inf)."""
    r, kappa = antideriv(P, a)
    Rt = arb_poly(fmpq_poly([to_fmpq(x) for x in r]))
    aa = arb(to_fmpq(a)); kap = arb(to_fmpq(kappa))
    K = kap * arb.const_sqrt_pi() / (2 * aa.sqrt())
    def F(y):
        x = y.sqrt()
        return x * Rt(y) * (-aa * y).exp() + K * (aa * y).sqrt().erf()
    def Ftail(y):  # integral from sqrt(y) to infinity
        x = y.sqrt()
        return -x * Rt(y) * (-aa * y).exp() + K * (aa * y).sqrt().erfc()
    return F, Ftail, K

def main(path):
    t0 = time.time()
    c, A, b, d = load(path)
    N = len(b) - 1
    print("c =", c, "A =", A, "N =", N, "prec", PREC, "refine bits", REFBITS)
    # sanity on Laguerre recurrence
    for (k, i) in [(5, 2), (7, 0), (9, 9), (12, 5)]:
        l = Fraction((-1) ** k, 1)
        from math import factorial
        l /= factorial(k)
        for ii in range(k - 1, i - 1, -1):
            l = -l * (ii + 1) * Fraction(2 * ii + 1, 2) / (k - ii)
        assert l == laguerre_direct(k, Fraction(-1, 2), i), (k, i)
    q = hat_poly(b, c)
    print("built q; t=%.1fs" % (time.time() - t0))
    # --- G side
    ivp, Bp, nodes, maxd = isolate_pos(b)
    print("p(y): %d positive real roots isolated (bound B=2^%d, nodes %d, depth %d); t=%.1fs" %
          (len(ivp), Bp.bit_length() - 1, nodes, maxd, time.time() - t0))
    rp = refine(b, ivp, REFBITS)
    if len(rp) >= 2:
        print("refined; largest root y ~ %.6f (x ~ %.6f), smallest %.6f; min gap in y %.3e" % (
            float(rp[-1][0]), float(rp[-1][0]) ** .5, float(rp[0][0]),
            min(float(rp[i + 1][0] - rp[i][1]) for i in range(len(rp) - 1))))
    F, Ftail, K = make_F(b, c)
    M = arb(0); prev = arb(0); Fprev = arb(0)
    pieces = []
    for (lo, hi, s) in rp:
        Fy = F(ball(lo, hi))
        pieces.append(Fy - Fprev); Fprev = Fy
    if rp:
        pieces.append(Ftail(ball(rp[-1][0], rp[-1][1])))
    else:
        pieces.append(K + arb(0))
    # consistency: sum of pieces == K (total integral over (0,inf))
    tot = sum(pieces, arb(0))
    assert tot.overlaps(K), "pieces do not sum to total"
    # signs must alternate starting from sign p(0)>0
    sg = 1
    for pc in pieces:
        if sg > 0: assert pc > 0, "sign pattern violated"
        else: assert pc < 0, "sign pattern violated"
        M += abs(pc); sg = -sg
    M = 2 * M
    print("||G||_1 =", M.str(50), " rad", M.rad())
    print("int G = Ghat(0) =", (2 * K).str(40))
    # --- Ghat side: (1/sqrt(pi)) q(tau^2) e^{-tau^2} dtau, tau = pi t/sqrt(c); s=tau^2 > s0 = pi^2/c
    ivq, Bq, nodes, maxd = isolate_pos(q)
    print("q(s): %d positive real roots isolated (bound B=2^%d, nodes %d, depth %d); t=%.1fs" %
          (len(ivq), Bq.bit_length() - 1, nodes, maxd, time.time() - t0))
    rq = refine(q, ivq, REFBITS)
    s0 = arb.pi() ** 2 / arb(to_fmpq(c))
    aq = arb_poly(fmpq_poly([to_fmpq(x) for x in q]))
    # classify roots vs s0
    above = []
    for (lo, hi, s) in rq:
        bl = ball(lo, hi)
        if bl > s0: above.append((lo, hi, s))
        elif bl < s0: pass
        else: raise RuntimeError("root indistinguishable from s0")
    print("roots of Ghat in t>1: %d ; below: %d" % (len(above), len(rq) - len(above)))
    tt = [float(((lo * c) ** 0.5)) / 3.141592653589793 for lo, hi, s in above]
    print("first t-roots:", ["%.6f" % x for x in tt[:6]], " last:", ["%.6f" % x for x in tt[-3:]])
    if len(tt) >= 2: print("min gap in t among roots>1: %.3e" % min(tt[i + 1] - tt[i] for i in range(len(tt) - 1)))
    Fq, Fqtail, Kq = make_F(q, Fraction(1))
    Gh1 = (arb.pi() / arb(to_fmpq(c))).sqrt() * (-s0).exp() * aq(s0)
    print("Ghat(1) =", Gh1.str(30))
    assert Gh1 > 0 or Gh1 < 0
    sg = 1 if Gh1 > 0 else -1
    Fprev = Fq(s0); T = arb(0); Tall = arb(0)
    npos = 0
    for (lo, hi, s) in above:
        Fy = Fq(ball(lo, hi)); pc = Fy - Fprev; Fprev = Fy
        if sg > 0:
            assert pc > 0; T += pc; npos += 1
        else:
            assert pc < 0
        Tall += pc
        sg = -sg
    pc = Fqtail(ball(above[-1][0], above[-1][1])) if above else Fqtail(s0)
    if sg > 0:
        assert pc > 0; T += pc; npos += 1
    else:
        assert pc < 0
    Tall += pc
    assert Tall.overlaps(Fqtail(s0))
    T1 = T / arb.const_sqrt_pi()          # one-sided: int_1^inf (Ghat)_+ dt
    Tfull = 2 * T1                        # int_{|t|>1}
    print("int_{t>1} Ghat_+ dt (one side) =", T1.str(45))
    print("int_{|t|>1} Ghat_+ dt          =", Tfull.str(45), " rad", Tfull.rad(), " (#positive pieces %d)" % npos)
    G0 = arb(to_fmpq(b[0]))
    Aa = arb(to_fmpq(A))
    J = (G0 - Aa * Tfull) / M
    print("J (two-sided, as defined)      =", J.str(60), " rad", J.rad())
    Jone = (G0 - Aa * T1) / M
    print("J if only one side were used   =", Jone.str(30))
    print("J lower endpoint:", J.lower().str(60))
    if 'J_lower' in d:
        cl = arb(d['J_lower'])
        print("claimed J_lower:", d['J_lower'], " mine - claimed =", (J - cl).str(10), " J > claimed:", bool(J > cl))
    print("1/J =", (1 / J).str(50))
    print("total time %.1fs" % (time.time() - t0))
    return J

if __name__ == "__main__":
    main(sys.argv[1])
