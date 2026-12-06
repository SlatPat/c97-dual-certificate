#!/usr/bin/env python3
"""Negative/positive controls for verify_c97_tail_arb.py on certificate_tail.json.
Each control writes a modified certificate to a temporary directory, runs the checker and compares PASS/FAIL with the
expectation.  usage: controls.py certificate_tail.json"""
import sys, json, subprocess, tempfile, os, copy
from fractions import Fraction as F
here = os.path.dirname(os.path.abspath(__file__)); chk = os.path.join(here, 'verify_c97_tail_arb.py')
base = json.load(open(sys.argv[1])); tmp = tempfile.mkdtemp(prefix='c97ctl_')
fs = lambda q: '%d/%d' % (q.numerator, q.denominator)
def run(name, cert, expect, extra=()):
    path = os.path.join(tmp, 'c.json'); json.dump(cert, open(path, 'w'))
    r = subprocess.run([sys.executable, chk, path, '--quiet', *extra], capture_output=True, text=True)
    got = 'PASS' if r.returncode == 0 else 'FAIL'
    lines = [l for l in r.stdout.strip().splitlines() if 'REJECTED' in l or 'FAIL at' in l or 'lower bound' in l or 'tail x' in l]
    print('%-74s expect %s got %s  %s' % (name, expect, got, 'ok' if got == expect else '*** CONTROL MISBEHAVES ***'))
    for l in lines[:3]: print('        | ' + l.strip())
    return got == expect
ok = True
def mod(f):
    c = copy.deepcopy(base); f(c); return c
def setp(j, v): return lambda c: c['p'].__setitem__(j, fs(v))
def adda(k, dv): return lambda c: c['tail']['a'].__setitem__(k, fs(F(c['tail']['a'][k]) + dv))
def addy(k, dv): return lambda c: c['tail']['y'].__setitem__(k, fs(F(c['tail']['y'][k]) + dv))
def addp(j, dv): return lambda c: c['p'].__setitem__(j, fs(F(c['p'][j]) + dv))
ok &= run('0  unmodified certificate', base, 'PASS')
ok &= run('1a B = 1.1750175523541 (just above the sup)', base, 'PASS', ('--B', '1.1750175523541'))
ok &= run('1b B = 1.17501755235409 (just below the sup)', base, 'FAIL', ('--B', '1.17501755235409'))
ok &= run('1c B = 1.175017552354', base, 'FAIL', ('--B', '1.175017552354'))
ok &= run('1d B = 1.17501754819 (believed true value of C^+(4))', base, 'FAIL', ('--B', '1.17501754819'))
ok &= run('2a knot value p_500 := 1 + 1e-12 (outside [-3,1])', mod(setp(500, 1 + F(1, 10**12))), 'FAIL')
ok &= run('2b knot value p_3 := -3 - 1e-12 (outside [-3,1])', mod(setp(3, -3 - F(1, 10**12))), 'FAIL')
ok &= run('2c knot value p_500 += 1e-6 (inside range, changes h)', mod(addp(500, F(1, 10**6))), 'FAIL')
# NB: dh/da_k = 1_{|x|<y_k} - (Si(2 pi T (y_k+x)) + Si(2 pi T (y_k-x)))/pi is small away from x = y_k, so the sup is
# not very sensitive to a_k: a_1 += 1e-9 raises the sup by only 5.5e-12 (< margin 5.9e-12).
ok &= run('3a a_1 += 1e-6', mod(adda(0, F(1, 10**6))), 'FAIL')
ok &= run('3b a_1 += 1e-9, checked against B = 1.1750175523541 (which passes unmodified)', mod(adda(0, F(1, 10**9))), 'FAIL', ('--B', '1.1750175523541'))
ok &= run('3c a_7 -= 1e-6', mod(adda(6, -F(1, 10**6))), 'FAIL')
ok &= run('3d a_12 += 1e-8', mod(adda(11, F(1, 10**8))), 'FAIL')
ok &= run('3e a_1 += 1e-13 (far smaller than the margin B - sup = 5.9e-12)', mod(adda(0, F(1, 10**13))), 'PASS')
ok &= run('3f sign of a_3 flipped', mod(lambda c: c['tail']['a'].__setitem__(2, fs(-F(c['tail']['a'][2])))), 'FAIL')
ok &= run('4a y_1 += 1e-7', mod(addy(0, F(1, 10**7))), 'FAIL')
ok &= run('4b y_5 -= 1e-6', mod(addy(4, -F(1, 10**6))), 'FAIL')
ok &= run('5a all a_k scaled by 2 (sum|a_k| > 3T: tail could leave [-3,1])', mod(lambda c: c['tail'].__setitem__('a', [fs(2 * F(v)) for v in c['tail']['a']])), 'FAIL')
ok &= run('5b tail removed (psi = 0 beyond T)', mod(lambda c: c.pop('tail')), 'FAIL')
ok &= run('5c one tail term dropped (k = 12)', mod(lambda c: (c['tail']['a'].pop(), c['tail']['y'].pop())), 'FAIL')
ok &= run('6  X lowered to 4 (below y_12: tail bound invalid)', mod(lambda c: c.__setitem__('X', 4)), 'FAIL')
print('ALL CONTROLS BEHAVE AS EXPECTED' if ok else 'SOME CONTROL MISBEHAVES')
