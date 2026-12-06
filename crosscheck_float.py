#!/usr/bin/env python3
"""Non-rigorous cross-check (NumPy float64) of a C97 dual certificate, using a different closed form from the Arb checker:
    h(x) = (2/w) [ (1-p_0) sin(w) + p_n sin(w T) + sum_i (p_i - p_{i+1}) sin(w m_i) sinc(w l_i / 2) ],  w = 2 pi x,
with m_i, l_i the midpoint and length of segment i.  Scans a grid and refines the largest peaks.
usage: crosscheck_float.py certificate.json [xmax=6] [points_per_(1/T)=24]"""
import sys, json, numpy as np
from fractions import Fraction as F
cert = json.load(open(sys.argv[1])); xmax = float(sys.argv[2]) if len(sys.argv) > 2 else 6.0; f = float(sys.argv[3]) if len(sys.argv) > 3 else 24
t = np.array([float(F(s)) for s in cert['t']]); p = np.array([float(F(s)) for s in cert['p']]); B = float(F(cert['B']))
assert t[0] == 1 and np.all(np.diff(t) > 0) and p.min() >= -3 and p.max() <= 1
m = 0.5*(t[1:]+t[:-1]); l = np.diff(t); d = p[:-1]-p[1:]; T = t[-1]
def h(xs):
    out = np.empty(len(xs))
    for s in range(0, len(xs), 1500):
        x = xs[s:s+1500]; w = 2*np.pi*np.maximum(x, 1e-12)[:, None]
        o = ((2/w)*np.sin(w*m[None, :])*np.sinc(w*l[None, :]/(2*np.pi)))@d + (2/w[:, 0])*((1-p[0])*np.sin(w[:, 0]) + p[-1]*np.sin(w[:, 0]*T))
        o[x < 1e-12] = 2.0 + np.sum(l*(p[:-1]+p[1:]))
        out[s:s+1500] = o
    return out
xg = np.arange(0, xmax, 1.0/(f*T)); a = np.abs(h(xg)); best = a.max(); bx = xg[a.argmax()]; dx = xg[1]-xg[0]
idx = np.where((a[1:-1] >= a[:-2]) & (a[1:-1] >= a[2:]))[0]+1
for i in idx[np.argsort(a[idx])[-60:]]:
    xl = np.linspace(xg[i]-dx, xg[i]+dx, 41); al = np.abs(h(xl))
    if al.max() > best: best = al.max(); bx = xl[al.argmax()]
print('n = %d  T = %.6f  h(0) = %.10f  max|h| on [0,%g] ~ %.10f at x = %.6f   B = %.10f   %s' % (len(t)-1, T, a[0], xmax, best, bx, B, 'consistent (max < B)' if best < B else 'INCONSISTENT'))
