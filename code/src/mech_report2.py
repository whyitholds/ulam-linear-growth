import json
R=[json.loads(l) for l in open('w/res.jsonl')]
R.sort(key=lambda r:(r['p']=='all', r['p'], r['b'], r['k']))
L=2000
def cat(t):
    m=[x for x in t['match'] if x.startswith('m=') and not x.startswith('m=0')]; l=[x for x in t['match'] if x.startswith('line')]
    return 'BOTH' if m and l else 'm/(k+1)' if m else 'line' if l else 'NEITHER'
def fm(t): return ','.join(x.replace('(theta<1/L)','') for x in t['match']) or 'NEITHER'
def row(r):
    o='| %s | %s | %s | %d | %s | 2^%d |' % (r['name'], r['p'], r['b'], r['k'], 'flat' if r['fate']=='PLATEAU' else 'mixed' if r['fate']=='MIXED' else 'thin', r['E'])
    for tag in ('hi','lo'):
        t=r[tag]
        o+=' %.5g | %.0f | %.1f/%.1f%s | %s | %+.4f (%.4f) | %+.4f (%.4f) |' % (t['th'], t['S'], t['ctl_mean'], t['ctl_max'], '' if t['S']>1.5*t['ctl_max'] else ' ≈ctl', fm(t), t['cut'][0], t['cut'][1], t['unc'][0], t['unc'][1])
    o+=' %+.4f @ %.5f |' % (r['mneg'][1], r['mneg'][0])
    return o
hdr='| world | p | b | k | A3 fate | octave | θ* hi | S | ctl mean/max | match | cut Re (mod) | uncut Re (mod) | θ* lo | S | ctl mean/max | match | cut Re (mod) | uncut Re (mod) | cut min Re @ θ |'
sep='|'+'---|'*19
def sect(title, rs):
    print('\n### '+title); print(hdr); print(sep)
    for r in rs: print(row(r))
rnd=[r for r in R if r['p']!='all']
cutflat=[r for r in rnd if r['fate']!='THIN' and r['k']>=3 and not r['dupuncut']]
uncflat=[r for r in rnd if r['fate']!='THIN' and (r['k']==0 or r['dupuncut'])]
thin=[r for r in rnd if r['fate']=='THIN']
known=[r for r in R if r['p']=='all']
print('# RESULT — what frequency does the run cut plant? (mechanism/, 2026-12-03; scripts only)')
print('''
Columns: θ* = strongest frequency of the last full octave (cycles per integer; octave (2^(E-1), 2^E], E = min(A3 top, 2^24)), by FFT zero-padded 4× and refined locally (bounded 1-D maximisation of the exact sum); S = |X(θ*)|²/count (periodogram of the member indicator minus its density, normalised by the member count; ≈ Exp(1) per frequency under noise); ctl = mean / max over 5 controls (same count, same octave, random positions at the same density profile; the max of S over the same band, refined the same way); '≈ctl' = S < 1.5 × the controls' max. hi = θ ∈ [1e-3, ½], lo = θ ∈ [1e-5, 1e-3]. match: m=a/(k+1) = θ* within 1/L = 5e-4 of m/(k+1) (m ≥ 1; 'm=0' = θ* < 1/L, shown in lo band, NOT counted as a match); lineJx = within 10 % of J·1/(1.13·L) = J·4.425e-4, J = 1…5 (beyond J = 5 the 10 % bands tile the axis); NEITHER = none of these. Re (mod) = real part WITH SIGN (modulus) of B̂(θ*)/|B| for the CUT initial set and the UNCUT set of the same seed (B̂(θ) = Σ_b exp(−2πi b θ)). cut min Re @ θ = the cut set's most negative Re B̂(θ)/|B| over θ ∈ [0.01, ½] (step 1e-5, refined). Thin worlds (A3 fate THIN) are detrended by a 4-block linear interpolation of their density before the FFT (a falling density leaks into the lo band otherwise); the controls follow the same profile. k = 0: uncut. 'p' = basis probability in %.
''')
print('GATES. (1) Octave counts: all 46 regenerated worlds (code/gen.c = grow3.c with the cap exact, member lists dumped) equal A3’s stored out/a3/*.txt octave for octave, every complete octave below the regenerated height (gate=True ×46, w/res.jsonl). (2) Exact FFT recount (code/gate_fft.py): p60_b1_k3 to 2^24, 38 198 members — representations of every n ≤ 2^24 recounted from the member list by FFT convolution (distinct unordered pairs), member iff exactly one for n > L: **0 failures**; RED, member 7 863 741 removed from the recount list: **15 failures** (gate_fft.txt).')
sect('A. Flat worlds (A3 PLATEAU or MIXED), cut k ≥ 3, random bases', cutflat)
sect('B. Flat worlds, uncut (k = 0; p60_b3_k20 is the same world as p60_b3_k0, cut leaves it unchanged)', uncflat)
sect('C. The three worlds cut at k = 3 that still thin (detrended)', thin)
sect('D. Known answer: all of [1 … 2000] cut at each k (A3: plateaus at k = 4 … 20; k = 3 still falling at 2^22, time-capped; k = 0 uncut = regular, 2/2001)', known)
print('\n### COUNT (flat = PLATEAU or MIXED in A3; cut k ≥ 3; random bases; the k = 20 world equal to uncut excluded): %d worlds (%d PLATEAU, %d MIXED)' % (len(cutflat), sum(r['fate']=='PLATEAU' for r in cutflat), sum(r['fate']=='MIXED' for r in cutflat)))
def cnt(rs, tag):
    from collections import Counter
    c=Counter(cat(r[tag]) for r in rs); w=sum(r[tag]['S']<=1.5*r[tag]['ctl_max'] for r in rs)
    return 'm/(k+1) %d · long line %d · both %d · neither %d   (of the %d, S ≤ 1.5×control max: %d)' % (c['m/(k+1)'], c['line'], c['BOTH'], c['NEITHER'], len(rs), w)
print('- hi band θ ∈ [1e-3, ½]: '+cnt(cutflat,'hi'))
print('- lo band θ ∈ [1e-5, 1e-3]: '+cnt(cutflat,'lo'))
pl=[r for r in cutflat if r['fate']=='PLATEAU']
print('- PLATEAU only (%d): hi: %s' % (len(pl), cnt(pl,'hi'))); print('  lo: '+cnt(pl,'lo'))
print('- the 3 thin k = 3 worlds: hi: '+cnt(thin,'hi')); print('  lo: '+cnt(thin,'lo'))
print('- uncut flat (%d): hi: %s' % (len(uncflat), cnt(uncflat,'hi'))); print('  lo: '+cnt(uncflat,'lo'))
print('- known answer, cuts k = 3…20 (%d): hi: %s' % (len([r for r in known if r['k']>0]), cnt([r for r in known if r['k']>0],'hi'))); print('  lo: '+cnt([r for r in known if r['k']>0],'lo'))
# extra numbers (c)
near=[r for r in cutflat if abs(r['hi']['th']-r['mneg'][0])<=1/L]
print('- (c) extra, one number: flat cut worlds whose hi θ* lies within 1/L of the cut set’s most-negative-Re θ: %d of %d.' % (len(near), len(cutflat)))
neg=[r for r in cutflat if r['hi']['cut'][0]<0]; negl=[r for r in cutflat if r['lo']['cut'][0]<0]
print('- (c) sign of the cut set’s Re B̂(θ*)/|B|: hi band negative in %d of %d, lo band negative in %d of %d; uncut set: hi negative in %d, lo negative in %d.' % (len(neg), len(cutflat), len(negl), len(cutflat), sum(r['hi']['unc'][0]<0 for r in cutflat), sum(r['lo']['unc'][0]<0 for r in cutflat)))
print('- Cut worlds with hi θ* at the first harmonics: the hi band excludes θ < 1e-3, so the strongest hi peak of a line-train world is its 3rd harmonic (1.3e-3) or 4th (1.84e-3); the 1st/2nd sit in the lo band.')
