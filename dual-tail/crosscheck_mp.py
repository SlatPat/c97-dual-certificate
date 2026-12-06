#!/usr/bin/env python3
"""Independent NON-RIGOROUS cross-check of the closed form used by verify_c97_tail_arb.py.
For 20 pseudo-random points x it compares
  (a) the checker's enclosure of h(x) (Taylor polynomial of the closed form + step function, Arb), with
  (b) mpmath direct numerical integration of  2 int_0^inf psi(t) cos(2 pi x t) dt:
        [0,1] and every knot interval by mpmath.quad (no closed form), and the non-integrable tail
        2 int_T^inf sum_k a_k sin(2 pi y_k t)/(pi t) cos(2 pi x t) dt  by mpmath.quadosc (oscillatory quadrature with
        extrapolation; uses neither Si nor the indicator-function identity).
usage: crosscheck_mp.py certificate.json [seed]"""
import sys, json, random, time
from fractions import Fraction as F
import mpmath as mp
import verify_c97_tail_arb as V
from flint import arb, arb_poly

def checker_value(C, x):
    r = C.r; ci = int(x / (2 * r)); c = r + 2 * r * ci
    assert c - r <= x <= c + r and all(x != yk for yk in C.y)
    ch = C.taylor_hc(c); cs = C.taylor_si(c)
    co = [ch[k] + cs[k] for k in range(C.d + 1)]
    S = sum((C.a[k] for k in range(C.K) if C.y[k] > x), F(0))
    val = arb_poly(co)(V.q2arb(x - c)) + V.q2arb(S)
    return val, C.rem_up

def direct_value(C, x, dps=30):
    mp.mp.dps = dps
    xm = mp.mpf(x.numerator) / x.denominator; w = 2 * mp.pi * xm
    q = lambda v: mp.mpf(v.numerator) / v.denominator
    tot = 2 * mp.quad(lambda t: mp.cos(w * t), [0, 1])
    for j in range(C.n):
        tj, tj1, pj, sj = q(C.t[j]), q(C.t[j+1]), q(C.p[j]), q(C.s[j])
        tot += 2 * mp.quad(lambda t: (pj + sj * (t - tj)) * mp.cos(w * t), [tj, tj1])
    T = q(C.T)
    for k in range(C.K):
        yk, ak = q(C.y[k]), q(C.a[k])
        for al in (2 * mp.pi * (yk + xm), 2 * mp.pi * (yk - xm)):
            sg = 1 if al > 0 else -1; al = abs(al)
            # 2 sin(2 pi y t) cos(2 pi x t) = sin(2 pi (y+x) t) + sin(2 pi (y-x) t)
            # mpmath.quadosc integrates [T, first zero] by one Gauss-Legendre rule and sums the half-periods after it by
            # extrapolation; the zeros handed to it must start just above T (its omega= option starts at pi/omega,
            # which gives garbage when al*T is large), so pass them explicitly.
            n0 = int(mp.floor(al * T / mp.pi)) + 1
            tot += sg * ak / mp.pi * mp.quadosc(lambda t: mp.sin(al * t) / t, [T, mp.inf], zeros=lambda m: (n0 + m - 1) * mp.pi / al)
    return tot

if __name__ == '__main__':
    C = V.Cert(sys.argv[1]); C.prepare()
    rnd = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 97)
    pts = [F(rnd.randrange(1, 5 * 10**6), 10**6) for _ in range(12)]
    pts += [F(rnd.randrange(5 * 10**6, 48 * 10**6), 10**6) for _ in range(3)]
    for k in rnd.sample(range(C.K), min(C.K, 3)):                 # both sides of some jump points
        pts += [C.y[k] - F(1, 10**4), C.y[k] + F(1, 10**4)]
    pts = pts[:20] if C.K else pts + [F(rnd.randrange(1, 5 * 10**6), 10**6) for _ in range(5)]
    worst = 0; t0 = time.time()
    for x in pts:
        val, rem = checker_value(C, x); dv = direct_value(C, x)
        mid = mp.mpf(val.mid().str(40, radius=False)); diff = abs(mid - dv); worst = max(worst, diff)
        print('x = %-22.16g checker %s  direct %s  |diff| = %s' % (float(x), val.str(22), mp.nstr(dv, 22), mp.nstr(diff, 3)), flush=True)
    print('max |difference| over %d points: %s   (%.0fs)' % (len(pts), mp.nstr(worst, 3), time.time() - t0))
