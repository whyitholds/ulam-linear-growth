# plant_nofloor_numbers.py -- NEW in the package (not a program of the source runs): the numbers that the note quotes about the lower
# limit of the search for the strongest frequency. The readers plant_analyze.py, plant_dose_an.py, plant_sweep_an.py search the
# strongest frequency of a sequence from 1e-3; their copies plant_*_nf.py (one line each, see plant_nofloor.diff) search from 2^-18.
# mech_analyze_nf.py adds to the two bands of mech_analyze.py the band [2^-18, 1e-3] (key lo18). This program only reads output files.
#   python3 plant_nofloor_numbers.py plant JOBS ANALYSIS ANALYSIS_NF SWEEP SWEEP_NF DOSE_DIR DOSE_DIR_NF
#       JOBS: Table 4's job list; ANALYSIS, ANALYSIS_NF: plant_analyze.py's and plant_analyze_nf.py's output on those sequences;
#       SWEEP, SWEEP_NF: the res.jsonl of plant_sweep_an.py and of plant_sweep_an_nf.py; DOSE_DIR, DOSE_DIR_NF: the folders
#       holding the res{,_a0}_L{500,2000,8000}.jsonl of plant_dose_an.py and of plant_dose_an_nf.py (a file present in both is read)
#   python3 plant_nofloor_numbers.py cut RES_NF [WORLD ...]
#       RES_NF: the res.jsonl of mech_analyze_nf.py. With no WORLD: the counts over the 32 cut sequences and the worlds whose
#       strongest line differs between [1e-5, 1e-3] and [2^-18, 1e-3]. With WORLDs: only the lines of those worlds.
# Letters of a sequence, as in the note: TAKES theta0 (strongest frequency within 1.5e-5 of theta0 in Table 4, 3e-4 in Table 5, with
# strength > 3 x the largest of the five shuffled controls); the class (CURVE / FLAT / OTHER) of the readers of Table 5 and of the ten
# frequencies; LOCKED and within 3e-4 for the ten frequencies. A sequence is ON THE LONG LINE when its strongest frequency lies within
# 10 per cent of J x 1/(1.13 L), J = 1 .. 5, L = 2000, as in mech_analyze.py (the entry 'lineJx' of its match list).
import sys, re, json, os
import numpy as np

def rng(v, f='%.3f'):
    return (f + ' .. ' + f) % (min(v), max(v)) if v else 'none'

def t4(jobs, analysis):
    J = {l.split()[0]: l.split() for l in open(jobs) if l.strip()}
    A = {}
    for l in open(analysis):
        if not l.strip(): continue
        tag = l.split()[0]
        th = float(re.search(r'th=([-0-9.]+)', l).group(1))
        st = float(re.search(r'str=([0-9.]+)', l).group(1))
        cm, cx = map(float, re.search(r'ctl=([0-9.]+)/([0-9.]+)', l).group(1, 2))
        t0 = float(J[tag][1]); a = float(J[tag][2]); s = int(J[tag][3])
        A[tag] = dict(opp=(a != 0 and s == -1), takes=abs(th - t0) <= 1.5e-5 and st > 3 * cx, cm=cm, cx=cx)
    return A

def jl(f):
    return {r['tag']: r for r in map(json.loads, (l for l in open(f) if l.strip()))}

def plant(jobs, an, an_nf, sw, sw_nf, dd, dd_nf):
    A, B = t4(jobs, an), t4(jobs, an_nf)
    assert sorted(A) == sorted(B)
    n = len(A); bad = [t for t in A if A[t]['takes'] != B[t]['takes']]
    nt4 = n
    S, S2 = jl(sw), jl(sw_nf)
    assert sorted(S) == sorted(S2)
    n += len(S)
    bad += [t for t in S if (S[t]['cls'], S[t]['locked'], abs(S[t]['diff']) <= 3e-4) != (S2[t]['cls'], S2[t]['locked'], abs(S2[t]['diff']) <= 3e-4)]
    def tk(r): return r['strength'] > 3 * r['ctlmax'] and abs(r['diff']) <= 3e-4
    nd = 0
    for L in (500, 2000, 8000):
        for suf in ('', '_a0'):
            f, g = '%s/res%s_L%d.jsonl' % (dd, suf, L), '%s/res%s_L%d.jsonl' % (dd_nf, suf, L)
            if not (os.path.exists(f) and os.path.exists(g)): continue
            D, D2 = jl(f), jl(g)
            assert sorted(D) == sorted(D2)
            nd += len(D)
            bad += [t for t in D if (D[t]['cls'], tk(D[t])) != (D2[t]['cls'], tk(D2[t]))]
    n += nd
    print('SEQUENCES READ BOTH WAYS (strongest frequency searched from 1e-3 and from 2^-18): Table 4 %d, ten frequencies %d, Table 5 %d' % (nt4, len(S), nd))
    print('  sequences whose letters (takes theta0 / class / locked) differ: %d of %d%s' % (len(bad), n, ' ' + ' '.join(bad) if bad else ''))
    o, o2 = [r for r in A.values() if r['opp']], [r for r in B.values() if r['opp']]
    if o:
        print('  Table 4, tilted opposite zero (%d): shuffled controls (mean and max) %s from 1e-3, %s from 2^-18'
              % (len(o), rng([r['cm'] for r in o] + [r['cx'] for r in o]), rng([r['cm'] for r in o2] + [r['cx'] for r in o2])))
    o, o2 = [r for r in S.values() if r['s'] == -1], [r for r in S2.values() if r['s'] == -1]
    if o:
        print('  ten further frequencies, tilted opposite zero (%d): largest shuffled control %.4f from 1e-3, %.4f from 2^-18'
              % (len(o), max(r['ctlmax'] for r in o), max(r['ctlmax'] for r in o2)))

def cat(t):
    m = [x for x in t['match'] if x.startswith('m=') and not x.startswith('m=0')]; l = [x for x in t['match'] if x.startswith('line')]
    return 'both' if m and l else 'm/(k+1)' if m else 'line' if l else 'neither'

def cut(res, names):
    R = [json.loads(l) for l in open(res) if l.strip()]
    C = [r for r in R if r['p'] != 'all' and r['fate'] != 'THIN' and r['k'] >= 3 and not r['dupuncut']]
    if not names:
        print('CUT SEQUENCES: %d worlds read; the counted set (flat, cut k >= 3, random bases): %d' % (len(R), len(C)))
        for tag, name in (('hi', '[1e-3, 1/2]'), ('lo', '[1e-5, 1e-3]'), ('lo18', '[2^-18, 1e-3]')):
            c = [cat(r[tag]) for r in C]
            print('  strongest line in %-14s on the long line %d of %d, at m/(k+1) %d, neither %d' % (name, c.count('line') + c.count('both'), len(C), c.count('m/(k+1)'), c.count('neither')))
    for r in (C if not names else [r for r in R if r['name'] in names]):
        if (names or r['lo']['th'] != r['lo18']['th']):
            print('  LOW BAND %s: [1e-5, 1e-3] strongest %.3g (S %.0f), [2^-18, 1e-3] strongest %.3g (S %.0f)'
                  % (r['name'], r['lo']['th'], r['lo']['S'], r['lo18']['th'], r['lo18']['S']))

if __name__ == '__main__':
    k = sys.argv[1]
    if k == 'plant': plant(*sys.argv[2:9])
    elif k == 'cut': cut(sys.argv[2], sys.argv[3:])
    else: sys.exit('usage: see the head of this file')
