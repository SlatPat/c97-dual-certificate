#!/usr/bin/env python3
"""Rigorous checker (exact rationals + Arb ball arithmetic via python-flint) for a C97 dual certificate.

Certificate (JSON): {"A": "4", "t": [rationals, t[0] = 1 < t[1] < ... < t[n] = T], "p": [n+1 rationals], "B": rational,
                     optional "X" (default 40), "deg" (default 30), "rho" (default 3)}

It defines the even function psi:  psi = 1 on [0,1];  on (1, T] psi is linear on each [t_j, t_{j+1}] with psi(t_j) = p_j
(so psi(1+) = p_0: psi may jump at t = 1 and at t = T);  psi = 0 for t > T.   Claim checked:   sup_{x real} |h(x)| < B,   h(x) = int_R psi(t) e^{2 pi i x t} dt.
Together with  1-A <= p_j <= 1  this gives  C^+(A) <= B  (dual lemma), i.e.  C_97 >= 1/B  for A = 4.

Closed form (integration by parts), w = 2 pi x > 0:
    h(x) = (2/w) [ (1-p_0) sin(w) + p_n sin(w T) ] + (2/w^2) sum_j kappa_j cos(w t_j),
    kappa_j = s_{j-1} - s_j,  s_j = slope of psi on [t_j, t_{j+1}],  s_{-1} = s_n = 0.
h is even, so x >= 0 suffices:
  (1) x >= X:       |h| <= (2/w)(|1-p_0| + |p_n|) + (2/w^2) sum |kappa_j|  at w = 2 pi X   (decreasing in w)
  (2) 0 <= x <= X:  cells [c-r, c+r], c = r, 3r, 5r, ... (rational r).  On each cell the degree-d Taylor polynomial P
                    of h at c is computed from the closed form with Arb power-series arithmetic (c > 0, so w != 0),
                    |h(x) - P(x-c)| <= (2 pi r)^{d+1}/(d+1)! * nu_{d+1},   nu_m >= 2 int_0^inf |psi| t^m dt
                    (since h^{(m)}(x) = 2 int psi(t) (2 pi t)^m cos(2 pi x t + m pi/2) dt), and |P| is bounded on the
                    cell by adaptive bisection with  |P(s)| <= |P(s0)| + eta |P'(s0)| + eta^2/2 max_{ball}|P''|.
Usage: verify_c97_arb.py certificate.json [k K]      (optional: process only part k of K of the cells, 0 <= k < K;
       the claim is proved only when ALL parts k = 0, ..., K-1 report PASS for the same certificate file)
"""
import sys, json, time
from fractions import Fraction as F
from flint import arb, arb_mat, arb_poly, arb_series, ctx, fmpq

PREC = 256

def q2arb(q):
    return arb(fmpq(q.numerator, q.denominator))

class Cert:
    def __init__(self, path):
        ctx.prec = PREC
        cert = json.load(open(path))
        self.A = A = F(cert['A']); self.t = t = [F(s) for s in cert['t']]; self.p = p = [F(s) for s in cert['p']]
        self.Bq = F(cert['B']); self.n = n = len(t) - 1
        assert len(p) == n + 1 and n >= 1
        assert t[0] == 1 and all(t[j] < t[j+1] for j in range(n)), 'knots must start at 1 and increase'
        assert all(1 - A <= q <= 1 for q in p), 'values must lie in [1-A, 1]'
        self.T = T = t[n]
        self.s = s = [(p[j+1] - p[j]) / (t[j+1] - t[j]) for j in range(n)]
        self.kap = kap = [(s[j-1] if j > 0 else F(0)) - (s[j] if j < n else F(0)) for j in range(n + 1)]
        self.J0 = abs(1 - p[0]) + abs(p[n]); self.J1 = sum(abs(k) for k in kap)
        self.X = F(cert.get('X', 40)); self.d = d = int(cert.get('deg', 30)); rho = F(cert.get('rho', 3))
        ctx.cap = d + 2                               # power-series truncation length used by python-flint
        self.r = rho / (2 * F(22, 7) * T)             # rational cell radius (<= rho/(2 pi T) since pi < 22/7)
        self.B = q2arb(self.Bq); self.twopi = twopi = 2 * arb.pi()
        self.ncell = int(self.X / (2 * self.r)) + 1
        assert 2 * self.r * self.ncell >= self.X
    def nu(self, m):
        t, p, n = self.t, self.p, self.n
        tot = F(1, m + 1)
        for j in range(n):
            tot += max(abs(p[j]), abs(p[j+1])) * (t[j+1]**(m+1) - t[j]**(m+1)) / (m + 1)
        return 2 * tot
    def tail(self):
        wX = self.twopi * q2arb(self.X)
        return 2 * q2arb(self.J0) / wX + 2 * q2arb(self.J1) / (wX * wX)
    def prepare(self):
        d, n, t, kap, twopi = self.d, self.n, self.t, self.kap, self.twopi
        self.ta = [q2arb(v) for v in t]
        rowsE, rowsO = [], []
        tk = [F(1)] * (n + 1)
        for k in range(d + 1):
            ck = (twopi ** k) / arb(k + 1).gamma()
            row = [ck * q2arb(kap[j] * tk[j]) for j in range(n + 1)]
            (rowsE if k % 2 == 0 else rowsO).append(row)
            tk = [tk[j] * t[j] for j in range(n + 1)]
        self.ME = arb_mat(rowsE); self.MO = arb_mat(rowsO)
        self.p0a, self.pna, self.Ta = q2arb(1 - self.p[0]), q2arb(self.p[n]), q2arb(self.T)
        rem = (twopi * q2arb(self.r)) ** (d + 1) / arb(d + 2).gamma() * q2arb(self.nu(d + 1))
        self.rem_up = arb(rem.upper())
    def taylor(self, c):
        """arb_poly P with h(c+s) = P(s) + O(remainder); c exact rational > 0"""
        d, n = self.d, self.n
        wc = self.twopi * q2arb(c)
        cs, sn = [], []
        for j in range(n + 1):
            sj, cj = (wc * self.ta[j]).sin_cos()
            cs.append([cj]); sn.append([sj])
        ce = self.ME * arb_mat(cs); co = self.MO * arb_mat(sn)
        coef = []
        for k in range(d + 1):
            if k % 2 == 0:
                v = ce[k // 2, 0]; coef.append(v if k % 4 == 0 else -v)
            else:
                v = co[k // 2, 0]; coef.append(-v if k % 4 == 1 else v)
        Cser = arb_series(coef, d + 1)
        wser = arb_series([wc, self.twopi], d + 1)
        S1 = self.p0a * wser.sin() + self.pna * (wser * self.Ta).sin()
        hser = 2 * S1 / wser + 2 * Cser / (wser * wser)
        return arb_poly([hser[k] for k in range(d + 1)])
    def cell_bound(self, ci):
        """rigorous upper bound for |h| on cell ci, or None if it cannot be shown to be < B"""
        r = self.r; c = r + 2 * r * ci
        P = self.taylor(c); P1 = P.derivative(); P2 = P1.derivative()
        ra = q2arb(r); worst = arb(0); splits = 0
        stack = [(arb(0), ra, 0)]
        while stack:
            s0, eta, depth = stack.pop()
            ball = (s0 - eta).union(s0 + eta)
            bnd = abs(P(s0)) + eta * abs(P1(s0)) + eta * eta / 2 * abs(P2(ball)) + self.rem_up
            up = arb(bnd.upper())
            if up < self.B:
                if up > worst: worst = up
            else:
                if depth >= 40: return None, splits
                splits += 1
                h = eta / 2
                stack.append((s0 - h, h, depth + 1)); stack.append((s0 + h, h, depth + 1))
        return worst, splits

def main():
    C = Cert(sys.argv[1])
    part, nparts = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (0, 1)
    assert nparts >= 1 and 0 <= part < nparts, 'part index k must satisfy 0 <= k < K'
    tail = C.tail(); ok_tail = bool(tail < C.B)
    C.prepare()
    lo_idx = part * C.ncell // nparts; hi_idx = (part + 1) * C.ncell // nparts
    worst = arb(0); splits = 0; t0 = time.time(); fail = False
    for ci in range(lo_idx, hi_idx):
        w, sp = C.cell_bound(ci); splits += sp
        if w is None:
            fail = True; print('FAIL at cell', ci, 'centre', float(C.r + 2 * C.r * ci)); break
        if w > worst: worst = w
        if (ci - lo_idx) % 100 == 0:
            print('  cell %d (%d..%d of %d) x=%.4f worst so far %s  splits %d  %.0fs' % (ci, lo_idx, hi_idx, C.ncell, float(C.r + 2 * C.r * ci), worst.str(18), splits, time.time() - t0), flush=True)
    print('n =', C.n, ' T =', float(C.T), ' A =', C.A, ' B =', C.Bq, '=', float(C.Bq))
    print('range check of p_j in [1-A,1]: OK;  J0 =', float(C.J0), ' J1 =', float(C.J1))
    print('(1) tail x >= %s: bound %s  %s' % (C.X, tail.str(15), 'OK' if ok_tail else 'FAIL'))
    print('(2) cells %d..%d of %d covering [0, %s] (radius %.6g, degree %d, remainder <= %s): max bound %s, splits %d  %s'
          % (lo_idx, hi_idx, C.ncell, C.X, float(C.r), C.d, C.rem_up.str(8), worst.str(20), splits, 'FAIL' if fail else 'OK'))
    allok = ok_tail and not fail
    print('PART %d/%d RESULT: %s' % (part, nparts, 'PASS' if allok else 'FAIL'))
    if allok and nparts == 1:
        print('Hence sup|h| < B = %s, so C^+(4) <= B and C_97 >= 1/B = %.12f' % (C.Bq, float(1 / C.Bq)))
    sys.exit(0 if allok else 1)

if __name__ == '__main__':
    main()
