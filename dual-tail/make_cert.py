#!/usr/bin/env python3
"""Build certificate_tail.json from the optimiser's float64 output (a JSON file with keys t, p, y, a, T): every float is replaced by the exact decimal
rational given by its shortest round-trip string; p is clipped to [-3, 1] (no-op if already inside).  B is passed in."""
import json, sys
from fractions import Fraction as F
src = json.load(open(sys.argv[1])); B = sys.argv[2]; out = sys.argv[3]
t = [F(s) for s in src['t']]; p = [min(F(1), max(F(-3), F(s))) for s in src['p']]
y = [F(s) for s in src['y']]; a = [F(s) for s in src['a']]
assert t[0] == 1 and all(t[i] < t[i+1] for i in range(len(t)-1)) and t[-1] == F(src['T']).limit_denominator(10**6)
fs = lambda q: str(q.numerator) if q.denominator == 1 else '%d/%d' % (q.numerator, q.denominator)
cert = {"description": "Dual certificate for C^+(4) with sine tails: psi = 1 on [0,1]; piecewise linear through (t_j, p_j) on (1,T); "
        "psi(t) = sum_k a_k sin(2 pi y_k t)/(pi t) for t > T; even. Claim: ess sup |FT psi| < B, hence C^+(4) <= B and C_97 >= 1/B. "
        "Checked by verify_c97_tail_arb.py.",
        "A": "4", "B": B, "X": 48, "deg": 30, "rho": 3,
        "t": [fs(v) for v in t], "p": [fs(v) for v in p], "tail": {"y": [fs(v) for v in y], "a": [fs(v) for v in a]}}
json.dump(cert, open(out, 'w'), indent=0)
print('wrote', out, 'n+1 =', len(t), 'K =', len(y), 'B =', B)
