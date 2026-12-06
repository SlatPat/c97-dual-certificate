#!/usr/bin/env python3
"""Rigorous checker (exact rationals + Arb ball arithmetic via python-flint) for a C97 dual certificate WITH SINE TAILS.

Certificate (JSON):
  {"A": "4", "t": [rationals, t[0] = 1 < t[1] < ... < t[n] = T], "p": [n+1 rationals], "B": rational,
   optional "tail": {"y": [K rationals, 0 < y_1 < ... < y_K], "a": [K rationals]},
   optional "X" (default 48), "deg" (default 30), "rho" (default 3)}

It defines the even bounded function psi on the real line:
    psi = 1 on [0,1];
    on (1, T) psi is linear on each [t_j, t_{j+1}] with psi(t_j) = p_j (psi may jump at t = 1 and at t = T);
    for t > T:  psi(t) = sum_k a_k sin(2 pi y_k t) / (pi t)          (psi = 0 for t > T if there is no tail).
Feasibility (exact rational arithmetic):  1-A <= p_j <= 1 for all j, and  sum_k |a_k| <= 3 T min(1, A-1), which gives
|psi(t)| <= sum|a_k| / (pi t) < min(1, A-1) for t > T.  So 1-A <= psi <= 1 a.e. and psi = 1 on (-1,1).

Fourier transform (psi = L^1 part + L^2 part; see proof_note.txt), for x >= 0, x not in {y_k}:
    h(x) = S(x) + E(x),
    S(x) = sum_{k : y_k > x} a_k                                              (step function),
    E(x) = hc(x) - (1/pi) sum_k a_k [ Si(2 pi T (y_k + x)) + Si(2 pi T (y_k - x)) ]     (entire function),
    hc(x) = (2/w) [ (1-p_0) sin(w) + p_n sin(w T) ] + (2/w^2) sum_j kappa_j cos(w t_j),   w = 2 pi x > 0,
    kappa_j = s_{j-1} - s_j,  s_j = slope of psi on [t_j, t_{j+1}],  s_{-1} = s_n = 0.
E(x) = 2 int_0^T psi_eff(t) cos(2 pi x t) dt with psi_eff = psi - sum_k a_k sin(2 pi y_k t)/(pi t) on [0, T], hence
    |E^{(m)}(x)| <= (2 pi)^m nu_m,   nu_m >= 2 int_0^T |psi_eff(t)| t^m dt
    (nu_m = 2 [ 1/(m+1) + sum_j max(|p_j|,|p_{j+1}|) (t_{j+1}^{m+1} - t_j^{m+1})/(m+1) + sum_k |a_k| T^m / (3 m) ]).

Claim checked:  ess sup_{x real} |h(x)| < B.  h is even, so x >= 0 suffices:
  (1) x >= X (> y_K):  |h(x)| <= min( V/(pi x),  J0/(pi x) + J1/(2 pi^2 x^2) ) + sum_k |a_k| / (pi^2 T (x - y_k)),
        V = |1-p_0| + sum_j |p_{j+1}-p_j| + |p_n|,  J0 = |1-p_0| + |p_n|,  J1 = sum_j |kappa_j|;  decreasing in x.
  (2) 0 <= x <= X:  cells [c-r, c+r], c = r, 3r, 5r, ... (rational r).  On each cell the degree-d Taylor polynomial P of
        E at c is computed with Arb power series (hc from the closed form; the Si terms with Arb's si-series, at
        adaptively raised precision when 2 pi T (y_k - c) is small);  |E(x) - P(x-c)| <= (2 pi r)^{d+1}/(d+1)! nu_{d+1}.
        The cell is cut at the jump points y_k inside it; on each closed piece, with the constant S of its interior,
        |S + P| is bounded by adaptive bisection:
        |Q(s)| <= |Q(s0)| + eta |Q'(s0)| + eta^2/2 max_{ball}|Q''|  (Q = S + P).
        Bounding closed pieces covers both one-sided limits of h at every jump point.
A start-up self-test checks that python-flint keeps power-series coefficients up to index d (ctx.cap).
Also reported: a rigorous LOWER bound for ess sup|h| (max over the evaluated interior points of |Q(s0)| - remainder).

Usage: verify_c97_tail_arb.py certificate.json [k K] [--B rational] [--quiet]
       (optional k K: process only part k of K of the cells, 0 <= k < K; the claim is proved only when ALL parts
        k = 0..K-1 report PASS for the same certificate file and the same B.  --B overrides the certificate's B.)
"""
import sys, json, time
from fractions import Fraction as F
from flint import arb, arb_mat, arb_poly, arb_series, ctx, fmpq

PREC = 256
MAXPREC = 1 << 15
MAXDEPTH = 60

def q2arb(q):
    return arb(fmpq(q.numerator, q.denominator))

class CertError(Exception):
    pass

def need(cond, msg):
    if not cond:
        raise CertError(msg)

class Cert:
    def __init__(self, path, B_override=None):
        ctx.prec = PREC
        cert = json.load(open(path))
        self.A = A = F(cert['A']); self.t = t = [F(s) for s in cert['t']]; self.p = p = [F(s) for s in cert['p']]
        self.Bq = F(cert['B']) if B_override is None else F(B_override); self.n = n = len(t) - 1
        need(A >= 1, 'A >= 1 required')
        need(len(p) == n + 1 and n >= 1, 'length mismatch')
        need(t[0] == 1 and all(t[j] < t[j+1] for j in range(n)), 'knots must start at 1 and increase')
        need(all(1 - A <= q <= 1 for q in p), 'values p_j must lie in [1-A, 1]')
        self.T = T = t[n]
        tail = cert.get('tail') or {'y': [], 'a': []}
        self.y = y = [F(s) for s in tail['y']]; self.a = a = [F(s) for s in tail['a']]; self.K = K = len(y)
        need(len(a) == K, 'tail length mismatch')
        need(all(v > 0 for v in y) and all(y[k] < y[k+1] for k in range(K - 1)), 'tail frequencies must be positive and increasing')
        self.asum = asum = sum(abs(v) for v in a)
        # |tail(t)| <= asum/(pi t) < asum/(3T) for t > T; need it <= min(1, A-1) so that 1-A <= tail <= 1
        need(asum <= 3 * T * min(F(1), A - 1), 'tail amplitude too large: need sum|a_k| <= 3 T min(1, A-1)')
        self.s = s = [(p[j+1] - p[j]) / (t[j+1] - t[j]) for j in range(n)]
        self.kap = kap = [(s[j-1] if j > 0 else F(0)) - (s[j] if j < n else F(0)) for j in range(n + 1)]
        self.J0 = abs(1 - p[0]) + abs(p[n]); self.J1 = sum(abs(k) for k in kap)
        self.V = abs(1 - p[0]) + sum(abs(p[j+1] - p[j]) for j in range(n)) + abs(p[n])
        self.X = F(cert.get('X', 48)); self.d = d = int(cert.get('deg', 30)); rho = F(cert.get('rho', 3))
        need(d >= 4 and rho > 0, 'bad deg/rho')
        need(K == 0 or self.X > y[-1], 'X must exceed the largest tail frequency')
        ctx.cap = d + 2                               # power-series truncation length used by python-flint
        self.r = rho / (2 * F(22, 7) * T)             # rational cell radius (<= rho/(2 pi T) since pi < 22/7)
        self.B = q2arb(self.Bq); self.pi = arb.pi(); self.twopi = 2 * arb.pi()
        self.ncell = int(self.X / (2 * self.r)) + 1
        need(2 * self.r * self.ncell >= self.X, 'cells do not cover [0, X]')
    def nu(self, m):
        t, p, n = self.t, self.p, self.n
        tot = F(1, m + 1)
        for j in range(n):
            tot += max(abs(p[j]), abs(p[j+1])) * (t[j+1]**(m+1) - t[j]**(m+1)) / (m + 1)
        tot += self.asum * self.T**m / (3 * m)        # |sin(2 pi y t)/(pi t)| <= 1/(pi t) < 1/(3 t) on (0, T]
        return 2 * tot
    def tail(self):
        """rigorous upper bound for |h(x)|, all x >= X"""
        X = q2arb(self.X); pi = self.pi
        b1 = q2arb(self.V) / (pi * X)
        b2 = q2arb(self.J0) / (pi * X) + q2arb(self.J1) / (2 * pi * pi * X * X)
        bc = b1 if b1 < b2 else b2                    # both are valid bounds; either choice is rigorous
        bt = arb(0)
        for k in range(self.K):
            bt += q2arb(abs(self.a[k])) / (pi * pi * q2arb(self.T) * q2arb(self.X - self.y[k]))
        return bc + bt
    def selftest_series(self):
        """python-flint truncates every power series at min(ctx.cap, requested length) and returns 0 for coefficients
        beyond the truncation order.  Guard against a silently short series: with ctx.cap as set in __init__, the
        coefficients of index up to d of exp, sin, si, quotients and products must be present."""
        d = self.d
        z = arb_series([arb(0), arb(1)], d + 1); one = arb_series([arb(1)], d + 1)
        f = arb(d + 1).gamma()                                   # d!
        dd = d if d % 2 == 1 else d - 1                          # largest odd index <= d
        g = arb(dd + 1).gamma()                                  # dd!
        e = z.exp()[d] * f                                       # must be 1
        ok = e.overlaps(arb(1)) and bool(e.rad() < arb(2) ** (-100))
        ok = ok and bool(abs(z.sin()[dd] * g) > arb(1) / 2) and bool(abs(z.si()[dd] * g * dd) > arb(1) / 2)
        ok = ok and bool(abs((one / (one + z))[d]) > arb(1) / 2)
        ok = ok and bool(abs((z.exp() * z.exp())[d] * f) > arb(1))          # = 2^d
        ok = ok and bool(abs((z.exp() / (one + z) / (one + z))[d]) > arb(1) / 4)
        need(ok, 'power-series self-test failed (truncation order too small?)')
    def prepare(self):
        d, n, t, kap, twopi = self.d, self.n, self.t, self.kap, self.twopi
        self.selftest_series()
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
        self.rpow = [q2arb(self.r ** k) for k in range(d + 1)]
        self.si_escal = 0; self.si_maxprec = PREC
    def taylor_hc(self, c):
        """coefficients (arb) of the degree-d Taylor polynomial of hc at the exact rational c > 0"""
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
        return [hser[k] for k in range(d + 1)]
    def taylor_si(self, c):
        """coefficients of the degree-d Taylor polynomial at c of  -(1/pi) sum_k a_k [Si(2 pi T (y_k+x)) + Si(2 pi T (y_k-x))].
        Arb's si-series loses precision when its argument is small but nonzero, so the working precision is raised
        until the enclosures are tight; whatever comes out is a rigorous enclosure in any case."""
        d = self.d
        if self.K == 0:
            return [arb(0)] * (d + 1)
        prec = PREC
        while True:
            ctx.prec = prec
            try:
                tpT = 2 * arb.pi() * q2arb(self.T)
                tot = arb_series([arb(0)], d + 1)
                for k in range(self.K):
                    up = arb_series([tpT * q2arb(self.y[k] + c), tpT], d + 1)
                    um = arb_series([tpT * q2arb(self.y[k] - c), -tpT], d + 1)
                    tot = tot + q2arb(self.a[k]) * (up.si() + um.si())
                tot = tot * (-1 / arb.pi())
                coef = [tot[k] for k in range(d + 1)]
            finally:
                ctx.prec = PREC
            err = arb(0); good = True
            for k in range(d + 1):
                if not coef[k].is_finite():
                    good = False; break
                err += coef[k].rad() * self.rpow[k]
            if good and err < arb(2) ** (-150):
                return coef
            prec *= 2; self.si_escal += 1; self.si_maxprec = max(self.si_maxprec, prec)
            if prec > MAXPREC:
                return None
    def cell_bound(self, ci):
        """returns (upper, lower, splits): rigorous upper bound for sup|h| on cell ci (None if it cannot be shown to be
        < B) and a rigorous lower bound for ess sup|h|."""
        r = self.r; c = r + 2 * r * ci
        ch = self.taylor_hc(c); cs = self.taylor_si(c)
        if cs is None:
            return None, arb(0), 0
        base = [ch[k] + cs[k] for k in range(self.d + 1)]
        lo, hi = c - r, c + r
        cuts = [lo] + [v for v in self.y if lo < v < hi] + [hi]
        worst = arb(0); low = arb(0); splits = 0
        for i in range(len(cuts) - 1):
            a0, b0 = cuts[i], cuts[i+1]
            S = sum((self.a[k] for k in range(self.K) if self.y[k] >= b0), F(0))   # y_k > x for all x in (a0, b0)
            co = list(base); co[0] = co[0] + q2arb(S)
            P = arb_poly(co); P1 = P.derivative(); P2 = P1.derivative()
            stack = [(q2arb((a0 + b0) / 2 - c), q2arb((b0 - a0) / 2), 0)]
            while stack:
                s0, eta, depth = stack.pop()
                ball = (s0 - eta).union(s0 + eta)
                v0 = abs(P(s0))
                bnd = v0 + eta * abs(P1(s0)) + eta * eta / 2 * abs(P2(ball)) + self.rem_up
                lw = arb(v0.lower()) - self.rem_up
                if lw > low: low = lw
                up = arb(bnd.upper())
                if up < self.B:
                    if up > worst: worst = up
                else:
                    if depth >= MAXDEPTH: return None, low, splits
                    splits += 1
                    h = eta / 2
                    stack.append((s0 - h, h, depth + 1)); stack.append((s0 + h, h, depth + 1))
        return worst, low, splits

def main():
    args = sys.argv[1:]
    Bov = None; quiet = False
    if '--B' in args:
        i = args.index('--B'); Bov = args[i+1]; del args[i:i+2]
    if '--quiet' in args:
        quiet = True; args.remove('--quiet')
    try:
        C = Cert(args[0], Bov)
    except CertError as e:
        print('CERTIFICATE REJECTED:', e); print('RESULT: FAIL'); sys.exit(1)
    part, nparts = (int(args[1]), int(args[2])) if len(args) > 2 else (0, 1)
    assert nparts >= 1 and 0 <= part < nparts, 'part index k must satisfy 0 <= k < K'
    tail = C.tail(); ok_tail = bool(tail < C.B)
    try:
        C.prepare()
    except CertError as e:
        print('CHECKER SELF-TEST FAILED:', e); print('RESULT: FAIL'); sys.exit(1)
    lo_idx = part * C.ncell // nparts; hi_idx = (part + 1) * C.ncell // nparts
    worst = arb(0); low = arb(0); splits = 0; t0 = time.time(); fail = False
    for ci in range(lo_idx, hi_idx):
        w, lw, sp = C.cell_bound(ci); splits += sp
        if lw > low: low = lw
        if w is None:
            fail = True; print('FAIL at cell', ci, 'centre', float(C.r + 2 * C.r * ci), ' (lower bound for sup|h| so far: %s)' % low.str(22)); break
        if w > worst: worst = w
        if not quiet and (ci - lo_idx) % 100 == 0:
            print('  cell %d (%d..%d of %d) x=%.4f worst so far %s  splits %d  %.0fs' % (ci, lo_idx, hi_idx, C.ncell, float(C.r + 2 * C.r * ci), worst.str(18), splits, time.time() - t0), flush=True)
    print('n =', C.n, ' T =', float(C.T), ' A =', C.A, ' K =', C.K, ' B =', C.Bq, '= %.15f' % float(C.Bq))
    print('range check p_j in [1-A,1]: OK;  tail check sum|a_k| = %.6f <= 3 T min(1,A-1): OK;  V = %.6f  J0 = %.6f  J1 = %.6g' % (float(C.asum), float(C.V), float(C.J0), float(C.J1)))
    print('(1) tail x >= %s: bound %s  %s' % (C.X, tail.str(15), 'OK' if ok_tail else 'FAIL'))
    print('(2) cells %d..%d of %d covering [0, %s] (radius %.6g, degree %d, remainder <= %s): max upper bound %s, splits %d  %s'
          % (lo_idx, hi_idx, C.ncell, C.X, float(C.r), C.d, C.rem_up.str(8), worst.str(22), splits, 'FAIL' if fail else 'OK'))
    print('    rigorous lower bound for ess sup|h| from the points evaluated: %s' % low.str(22))
    if C.K: print('    (si-series precision raised %d times, max working precision %d bits)' % (C.si_escal, C.si_maxprec))
    allok = ok_tail and not fail
    print('PART %d/%d RESULT: %s   (%.0fs)' % (part, nparts, 'PASS' if allok else 'FAIL', time.time() - t0))
    if allok and nparts == 1:
        print('Hence ess sup|h| < B = %s, so C^+(%s) <= B and (A = 4) C_97 >= 1/B = %.13f' % (C.Bq, C.A, float(1 / C.Bq)))
    sys.exit(0 if allok else 1)

if __name__ == '__main__':
    main()
