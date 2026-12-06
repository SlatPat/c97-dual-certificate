#!/usr/bin/env python3
"""NON-RIGOROUS dense cross-check: in EVERY cell of the checker, at 3 pseudo-random points, compare the checker's
Taylor-polynomial value of h (Arb; hc power series + Arb si-series + step function) with an mpmath evaluation of the
closed form written differently (segment form of hc as in crosscheck_float.py of the audited repository, and
mpmath.si), 30 digits.  This exercises Arb's si-series and the cell bookkeeping in all cells.
usage: crosscheck_dense.py certificate.json"""
import sys, random, time
from fractions import Fraction as F
import mpmath as mp
import verify_c97_tail_arb as V
from flint import arb_poly
mp.mp.dps = 30
C = V.Cert(sys.argv[1]); C.prepare(); rnd = random.Random(1234)
q = lambda v: mp.mpf(v.numerator) / v.denominator
tm = [q(v) for v in C.t]; pm = [q(v) for v in C.p]; ym = [q(v) for v in C.y]; am = [q(v) for v in C.a]; T = q(C.T)
mid = [(tm[j] + tm[j+1]) / 2 for j in range(C.n)]; half = [(tm[j+1] - tm[j]) / 2 for j in range(C.n)]; dp = [pm[j] - pm[j+1] for j in range(C.n)]
def h_mp(x):
    w = 2 * mp.pi * x
    # hc = (2/w)[(1-p0) sin w + p_n sin wT + sum_j (p_j - p_{j+1}) sin(w m_j) sinc(w l_j/2)]
    s = (1 - pm[0]) * mp.sin(w) + pm[-1] * mp.sin(w * T)
    for j in range(C.n):
        z = w * half[j]
        s += dp[j] * mp.sin(w * mid[j]) * (mp.sin(z) / z)
    val = 2 * s / w
    for k in range(C.K):
        val += am[k] * ((1 if x < ym[k] else 0) - (mp.si(2 * mp.pi * T * (ym[k] + x)) + mp.si(2 * mp.pi * T * (ym[k] - x))) / mp.pi)
    return val
worst = mp.mpf(0); big = mp.mpf(0); t0 = time.time(); npt = 0
for ci in range(C.ncell):
    r = C.r; c = r + 2 * r * ci
    ch = C.taylor_hc(c); cs = C.taylor_si(c); co = [ch[k] + cs[k] for k in range(C.d + 1)]
    for _ in range(3):
        x = c + r * F(rnd.randrange(-999999, 1000000), 10**6)
        if x <= 0 or x in C.y: continue
        S = sum((C.a[k] for k in range(C.K) if C.y[k] > x), F(0))
        val = arb_poly(co)(V.q2arb(x - c)) + V.q2arb(S)
        hv = h_mp(q(x)); d = abs(mp.mpf(val.mid().str(40, radius=False)) - hv); npt += 1
        if d > worst: worst = d; wx = x
        if abs(hv) > big: big = abs(hv); bx = x
print('%d points in %d cells: max |checker - mpmath closed form| = %s (at x = %.6f);  max |h| over the sample = %s at x = %.6f   (%.0fs)'
      % (npt, C.ncell, mp.nstr(worst, 3), float(wx), mp.nstr(big, 15), float(bx), time.time() - t0))
