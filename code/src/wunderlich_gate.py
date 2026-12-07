# Known answer: Wunderlich 1971 Table I (printed p. 253, read on the page image). Gate on starts (a), (c), (d): every printed figure within
# one unit of its last printed digit. Reading 'as his program ran': convention A (start k <= 100), sum to [n/2] (the k = n/2 square
# included; the printed formula (1) says [(n-1)/2]), IBM 360 short hex float with chopping emulated (arith.c mode 2).
# REDs: a shifted expected value; a perturbed start; the printed formula in double precision (a discriminator).
import subprocess, os, sys, math
HERE = os.path.dirname(os.path.abspath(__file__)); ARITH = os.path.join(os.environ.get('ULAM_BIN', HERE), 'wunderlich_arith')
FA, FB = 0.3833113227155613, -0.0024418083706051743
PRINTED = {'a': (0.02792, 5.2336, 249.274), 'b': (0.02783, 5.2375, 249.159), 'c': (0.02789, 5.2349, 249.575),
           'd': (0.02791, 5.2338, 249.327), 'e': (0.000000111, 18.95423, 417.737), 'f': (0.02787, 5.2355, 249.706)}
UNIT = {k: (1e-5, 1e-4, 1e-3) for k in 'abcdf'}; UNIT['e'] = (1e-9, 1e-5, 1e-3)
START = {'a': ['sqrt'], 'b': ['log', '0'], 'c': ['const', '0.26'], 'd': ['const', '0.2187'], 'e': ['inv'], 'f': ['lin', repr(FA), repr(FB)]}

def ours(letter, mode=2, diag=True, start=None):
    env = dict(os.environ); env.pop('DIAG', None)
    if diag: env['DIAG'] = '1'
    o = subprocess.run([ARITH, str(mode)] + (start or START[letter]), capture_output=True, text=True, env=env, check=True).stdout.split()
    return float(o[o.index('p(5000)') + 1]), float(o[o.index('s(5000)') + 1]), float(o[o.index('S') + 1])

def units(letter, vals, printed=None):
    pr = printed or PRINTED[letter]; return [(v - q) / u for v, q, u in zip(vals, pr, UNIT[letter])]

def gate(rows):   # rows: {letter: units}; PASS iff a, c, d all within 1 unit
    return all(abs(x) <= 1.0 for L in 'acd' for x in rows[L])

if __name__ == '__main__':
    print('reading: start k<=100, sum to [n/2], IBM-360 short float chopped')
    rows = {}
    for L in 'abcdef':
        v = ours(L); rows[L] = units(L, v)
        print(f'  ({L}) ours p {v[0]:.6g} s {v[1]:.5f} S {v[2]:.3f} | printed {PRINTED[L][0]:.6g} {PRINTED[L][1]:.5f} {PRINTED[L][2]:.3f}'
              f' | departure in last-digit units: p {rows[L][0]:+.2f} s {rows[L][1]:+.2f} S {rows[L][2]:+.2f}')
    g = gate(rows); print('GATE (a, c, d within one unit on every printed figure):', 'PASS' if g else 'FAIL')
    # RED 1: the expected S of (c) shifted by three units
    r1 = dict(rows); r1['c'] = units('c', ours('c'), (0.02789, 5.2349, 249.578)); print('RED shifted expected S(c) 249.575 -> 249.578:', 'PASS' if gate(r1) else 'FAIL (detected)')
    # RED 2: start (c) perturbed 0.26 -> 0.2605
    r2 = dict(rows); r2['c'] = units('c', ours('c', start=['const', '0.2605'])); print('RED start (c) 0.26 -> 0.2605:', 'PASS' if gate(r2) else 'FAIL (detected)', ['%+.1f' % x for x in r2['c']])
    # RED 3 (discriminator): the printed formula [(n-1)/2] in IEEE double
    r3 = {L: units(L, ours(L, mode=0, diag=False)) for L in 'acd'}; print('printed formula, double:', 'PASS' if gate(r3) else 'FAIL', {L: ['%+.1f' % x for x in r3[L]] for L in 'acd'})
    r4 = {L: units(L, ours(L, mode=0, diag=True)) for L in 'acd'}; print('[n/2] form, double (no chopping):', 'PASS' if gate(r4) else 'FAIL', {L: ['%+.1f' % x for x in r4[L]] for L in 'acd'})
    r5 = {L: units(L, ours(L, mode=2, diag=False)) for L in 'acd'}; print('printed formula, chopped:', 'PASS' if gate(r5) else 'FAIL', {L: ['%+.1f' % x for x in r5[L]] for L in 'acd'})
    sys.exit(0 if g else 1)
