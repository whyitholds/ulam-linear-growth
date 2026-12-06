"""Figure 3 of the note (U(5, 7): each late term's pair on the square of the two summands' phases) and its caption numbers,
from the bitset of ugen (the package's own generator): $ULAM_BITS/u5_7.bits, ugen 5 7 2097152.
The sequence is NOT typed in and the frequency is NOT typed in: theta is found by the reader below (FFT of the terms above 1000,
zero-padded 8x, golden-section refinement on direct sums) and only then compared with the caption's 0.4899911788 to ten digits.
usage: python3 u57_fig3.py [--shift X] [--drop I]     (the two options are the REDs: theta + X after the reader; term number I removed)
writes $ULAM_FIGS/fig_torus_3_u57.{pdf,png}, fig3_caption_numbers.txt, fig3_points.tsv, theta57.txt (default folder .)"""
import os, sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
BITS = os.path.join(os.environ.get('ULAM_BITS', './bits'), 'u5_7.bits')
OUTD = os.environ.get('ULAM_FIGS', '.'); os.makedirs(OUTD, exist_ok=True)
CE = 21; CAP = 1 << CE
CAPTION_THETA = '0.4899911788'          # the caption's printed frequency (ten digits): a comparison, never an input
SHIFT = float(sys.argv[sys.argv.index('--shift') + 1]) if '--shift' in sys.argv else 0.0
DROP = int(sys.argv[sys.argv.index('--drop') + 1]) if '--drop' in sys.argv else None
bitsarr = np.unpackbits(np.fromfile(BITS, dtype=np.uint8), bitorder='little')[:CAP + 1]
mem = np.flatnonzero(bitsarr).astype(np.int64)
if DROP is not None: mem = np.delete(mem, DROP)                 # RED input: one term removed
L = []   # caption lines
def emit(s): L.append(s); print(s, flush=True)

def _L(n):
    L_ = 1
    while L_ < 2 * (n + 1): L_ *= 2
    return L_
def selfpairs(A):
    """number of unordered pairs {p, q}, p != q, both in A, p + q = n, for n = 0..len(A)-1 (FFT, rounded, error returned)"""
    n = len(A) - 1; L_ = _L(n)
    f = np.fft.rfft(A.astype(np.float64), L_)
    c = np.fft.irfft(f * f, L_)[:n + 1]; del f
    ci = np.rint(c).astype(np.int64); err = float(np.max(np.abs(c - ci)))
    k = np.arange(n + 1)
    diag = np.zeros(n + 1, np.int64); ev = (k % 2 == 0); diag[ev] = A[k[ev] // 2]
    r = ci - diag
    assert np.all(r % 2 == 0)
    return (r // 2).astype(np.int32), err
# ---- exact FFT recount of every integer n = 8..CAP (+ a RED: two planted errors must be caught)
def recount(members):
    A = np.zeros(CAP + 1, bool); A[members] = True
    r, err = selfpairs(A)
    n = np.arange(CAP + 1); rule = (r == 1)                     # exactly one rep as a sum of two distinct terms
    bad = (n >= 8) & (A != rule)
    return int(bad.sum()), err, r, A
fails, err, r, A = recount(mem)
emit(f'Generator: ugen (the package generator), seeds 5, 7; n > 7 admitted iff exactly one representation as a sum of two distinct earlier terms; to 2^{CE} = {CAP}; {len(mem)} terms.')
emit(f'FFT recount of every integer n = 8..{CAP} (representations of n as a sum of two distinct terms; term <=> exactly 1): failures = {fails} (max FFT rounding error {err:.2e}).')
if fails != 0: sys.exit('RULE GATE FAILED: the list is not the rule\'s sequence (failures %d)' % fails)
m_drop = np.delete(mem, 1000)                                   # RED 1: delete one term
m_add = np.sort(np.append(mem, 10))                             # RED 2: add one nonmember (10)
assert 10 not in mem
f1 = recount(m_drop)[0]; f2 = recount(m_add)[0]
emit(f'RED (the recount must fail on planted errors): one term deleted ({mem[1000]}) -> failures {f1}; one non-term added (10) -> failures {f2}.')
assert f1 > 0 and f2 > 0
# ---- density by doubling
cnt = {j: int(((mem > (1 << j)) & (mem <= (1 << (j + 1)))).sum()) for j in range(13, 21)}
emit('Density by doubling, terms in (2^j, 2^(j+1)] for j = 13..20: ' + ', '.join(f'{j}: {c} ({c / (1 << j):.4f} per integer of 2^j)' for j, c in cnt.items()))
emit('Ratios of successive octaves: ' + ', '.join(f'{cnt[j + 1] / cnt[j]:.4f}' for j in range(13, 20)) + f'; terms up to 2^13: {int((mem <= 1 << 13).sum())}, up to 2^21: {len(mem)}, ratio {len(mem) / (mem <= 1 << 13).sum():.4f}.')
# ---- the reader: |sum exp(2 pi i theta m)| / count, terms above 1000, theta in [1e-3, 1/2], zero-padded 8x, refined locally
big = mem[mem > 1000]; nb = len(big)
NP = 1 << 24; ind = np.zeros(NP); ind[big] = 1.0
F = np.abs(np.fft.rfft(ind))[:NP // 2 + 1] / nb; th = np.arange(len(F)) / NP
msk = (th >= 1e-3) & (th <= 0.5); i0 = int(np.argmax(np.where(msk, F, -1)))
srt = np.argsort(np.where(msk, F, -1))[::-1]
def S(t): return abs(np.exp(2j * np.pi * np.mod(big.astype(np.float64) * t, 1.0)).sum()) / nb
lo, hi = th[i0] - 2.0 / NP, th[i0] + 2.0 / NP
for _ in range(60):                                              # golden-section refine of the local maximum
    a = lo + (hi - lo) * 0.381966; b = lo + (hi - lo) * 0.618034
    if S(a) < S(b): lo = a
    else: hi = b
theta_read = (lo + hi) / 2
theta = theta_read + SHIFT; strength = S(theta)
second = next((th[k], F[k]) for k in srt[:200000] if abs(th[k] - theta_read) > 5e-5)
Fm = np.where(msk, F, 0); med = float(np.median(F[msk]))
emit(f'Reader (terms above 1000, count {nb}, theta in [1e-3, 1/2], zero-padded to 2^24 = 8x the data, top refined by golden section on direct sums): theta = {theta:.8f} (full double {theta!r}), |sum|/count = {strength:.5f}; next-highest FFT line away from it: theta {second[0]:.8f}, {second[1]:.5f}; median over the grid {med:.5f}.')
ten = f'{theta:.10f}'
print(f'theta read from the terms, ten digits: {ten}; the caption prints {CAPTION_THETA}: {"EQUAL" if ten == CAPTION_THETA else "DIFFERS"}')
ph = lambda n: float((n * theta) % 1.0)
inW = lambda v: (v > 1 / 3) & (v < 2 / 3)
phase_big = np.mod(big.astype(np.float64) * theta, 1.0)
inside = int(inW(phase_big).sum())
emit(f'Terms above 1000 whose phase lies in the middle third (1/3, 2/3): {inside} of {nb} = {inside / nb:.5f}; outside: {nb - inside}.')
emit(f'Phases of 5, 7, 12 at theta: {ph(5):.6f}, {ph(7):.6f}, {ph(12):.6f}.')
# ---- late terms: top doublings (2^19, 2^21], seeded subsample of 20000, unique pair of each
late_all = mem[mem > (1 << 19)]
rng = np.random.default_rng(0)
late = np.sort(rng.choice(late_all, 20000, replace=False)) if len(late_all) > 20000 else late_all
ps, qs = [], []
for m in late:
    c = mem[:np.searchsorted(mem, m, side='left')]; c = c[c * 2 < m]; ok = c[A[m - c]]
    assert len(ok) == 1, (m, ok)
    ps.append(ok[0]); qs.append(m - ok[0])
ps = np.array(ps); qs = np.array(qs); assert np.all(A[ps]) and np.all(A[qs]) and np.all(ps < qs)
x = np.mod(ps * theta, 1.0); y = np.mod(qs * theta, 1.0); s = np.mod(late * theta, 1.0)
both = inW(x) & inW(y); one = inW(x) ^ inW(y); none = ~inW(x) & ~inW(y)
emit(f'Plotted: {len(late)} terms m in (2^19, 2^21] (seeded subsample of {len(late_all)}), each at the phases of its unique pair m = p + q, p < q: both summands in the arc (middle third) {int(both.sum())}; one outside {int(one.sum())}; both outside {int(none.sum())}; the sum m itself in the middle third: {int(inW(s).sum())}.')
open(os.path.join(OUTD, 'fig3_caption_numbers.txt'), 'w').write('\n'.join(L) + '\n')
open(os.path.join(OUTD, 'theta57.txt'), 'w').write(f'{float(theta)!r}\n{ten}\n')
with open(os.path.join(OUTD, 'fig3_points.tsv'), 'w') as f:
    f.write('m\tp\tq\tphase_p\tphase_q\n')
    for a_, b_, c_, d_, e_ in zip(late, ps, qs, x, y): f.write(f'{a_}\t{b_}\t{c_}\t{d_:.10f}\t{e_:.10f}\n')
# ---- draw (the figure-3 style)
BLUE, ORG, GREY = '#2b5d8a', '#d9622b', '#555555'
fig, ax = plt.subplots(figsize=(9, 9.4), dpi=110)
g = np.linspace(0, 1, 1201); X, Y = np.meshgrid(g, g); B = inW((X + Y) % 1.0)
ax.imshow(np.where(B, 1.0, np.nan), origin='lower', extent=[0, 1, 0, 1], cmap='Greens', vmin=0, vmax=3, alpha=.35, zorder=0, interpolation='nearest')
ax.add_patch(plt.Rectangle((1/3, 1/3), 1/3, 1/3, fill=False, ec='k', lw=2, zorder=3))
for a_, b_ in [(0, 1/3), (2/3, 1)]:
    ax.axvspan(a_, b_, color='#f3d9c9', alpha=.45, zorder=0, lw=0); ax.axhspan(a_, b_, color='#f3d9c9', alpha=.45, zorder=0, lw=0)
ax.plot([0, 1], [0, 1], ls='--', c=GREY, lw=1.3, zorder=3)
for msk_, c in ((both, BLUE), (one, ORG), (none, '#8a2b6a')):
    ax.scatter(x[msk_], y[msk_], s=2, c=c, lw=0, zorder=2, rasterized=True)
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect('equal')
ax.set_xlabel('phase of the smaller summand', fontsize=14); ax.set_ylabel('phase of the larger summand', fontsize=14)
ax.set_title("U(5, 7): each late term's pair on the square of the two summands' phases", fontsize=13)
ax.tick_params(labelsize=12)
h = [Patch(fc='#7fbf7f', alpha=.5, label="band: the sum's phase lies in W (the middle third)"),
     Patch(fc='none', ec='k', lw=2, label='square W × W (middle third × middle third)'),
     Patch(fc='#f3d9c9', label="one summand outside the middle third (outliers' strips)"),
     Line2D([], [], ls='--', c=GREY, label='fold line (phase of p = phase of q)'),
     Line2D([], [], marker='o', ls='', c=BLUE, ms=5, label=f'both summands in W ({both.mean()*100:.2f}%)'),
     Line2D([], [], marker='o', ls='', c=ORG, ms=5, label=f'one summand outside W ({one.mean()*100:.2f}%)'),
     Line2D([], [], marker='o', ls='', c='#8a2b6a', ms=5, label=f'both outside W ({none.mean()*100:.2f}%)')]
ax.legend(handles=h, loc='upper center', bbox_to_anchor=(0.5, -0.09), ncol=2, fontsize=10, framealpha=.95)
fig.text(0.5, 0.004, f"{len(late):,} terms m in (2¹⁹, 2²¹] (the top doublings), m = p + q with p < q (m's unique pair);\nfrequency θ = {theta:.8f}; both halves of the fold drawn.", ha='center', fontsize=9.5)
fig.tight_layout(rect=[0, 0.035, 1, 1])
for e in ('pdf', 'png'): fig.savefig(os.path.join(OUTD, f'fig_torus_3_u57.{e}'), dpi=130, **({'metadata': {'CreationDate': None}} if e == 'pdf' else {}))
