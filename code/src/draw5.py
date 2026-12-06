import os, sys, json
# usage: python3 draw5.py TERMS.npy DUMP24.u32 FREQ5.json   (TERMS.npy: the first 20000 terms of U(1,2); DUMP24.u32 and FREQ5.json: from grow and grow_freq5.py)
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from torus_common import load_bits
from classical_fit import fit_theta
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
OUTD = os.environ.get('ULAM_FIGS', '.')
inW = lambda v: (v > 1/3) & (v < 2/3)
BLUE, ORG, PUR, GREY = '#2b5d8a', '#d9622b', '#8a2b6a', '#555555'
def chi2(x, y, g=8):
    H, _, _ = np.histogram2d(x, y, bins=g, range=[[0, 1], [0, 1]]); e = len(x) / g**2
    return float(((H - e) ** 2 / e).sum()), g * g - 1, float(H.max() / e), int((H == 0).sum())
# ---------- LEFT: classical (as before)
npy = np.load(sys.argv[1])
M = load_bits(1, 2)
assert np.array_equal(np.flatnonzero(M[:int(npy[-1]) + 1]), npy)
print('bits agree with the terms on the overlap: True')
X, _ = fit_theta(np.flatnonzero(M))     # the line, fitted from the terms up to 1e7 (no stored constant)
print('line theta fitted from the terms up to 1e7: %.12g' % (X / 2.0 ** 64))
mem = np.flatnonzero(M[:10**6 + 1]); late = mem[mem >= 10**5]
rng = np.random.default_rng(0)
if len(late) > 20000: late = np.sort(rng.choice(late, 20000, replace=False))
place = lambda n: (int(n) * X % 2 ** 64) / 2.0 ** 64
rows = []
for m in late:
    c = mem[mem * 2 < m]; ok = c[M[m - c]]; assert len(ok) == 1
    p = int(ok[0]); q = int(m) - p; assert M[p] and M[q] and p < q
    rows.append((int(m), p, q, place(p), place(q), place(m)))
xl = np.array([r[3] for r in rows]); yl = np.array([r[4] for r in rows]); sl = np.array([r[5] for r in rows])
# ---------- RIGHT: decreasing sequence from a thick random initial set
Nn = 1 << 24; LO = 1 << 23
seqm = np.fromfile(sys.argv[2], dtype=np.uint32).astype(np.int64)
isb = np.zeros(Nn + 1, bool); isb[seqm] = True
el = seqm[(seqm > LO) & (seqm <= Nn)]
fq = json.load(open(sys.argv[3]))
th = fq['seq']['theta>=1e-3'][0]; s_seq = fq['seq']['theta>=1e-3'][1]; s_ctl = fq['ctl']['theta>=1e-3'][1]
assert len(el) == fq['count'] == 6162
rows2 = []
for m in el:
    c = seqm[seqm * 2 < m]; ok = c[isb[m - c]]; assert len(ok) == 1, (m, ok)
    p = int(ok[0]); q = int(m) - p; assert isb[p] and isb[q] and p < q
    rows2.append((int(m), p, q, (p * th) % 1.0, (q * th) % 1.0, (int(m) * th) % 1.0))
xr = np.array([r[3] for r in rows2]); yr = np.array([r[4] for r in rows2]); sr = np.array([r[5] for r in rows2])
with open(os.path.join(OUTD, 'fig5b_points.tsv'), 'w') as f:
    f.write('m\tp\tq\tphase_p\tphase_q\tphase_m\tfold_x\tfold_y\n')
    for r in rows2: f.write('\t'.join(map(str, r)) + f'\t{min(r[3], r[4]):.12f}\t{max(r[3], r[4]):.12f}\n')
stats = {'left': dict(n=len(rows), sum_in_W=float(inW(sl).mean()), both_in=float((inW(xl) & inW(yl)).mean()), chi2=chi2(xl, yl)),
         'right': dict(n=len(rows2), sum_in_W=float(inW(sr).mean()), both_in=float((inW(xr) & inW(yr)).mean()), chi2=chi2(xr, yr))}
print(json.dumps(stats, indent=1))
# ---------- draw
def panel(ax, x, y, title):
    fx, fy = np.minimum(x, y), np.maximum(x, y)
    g = np.linspace(0, 1, 1201); X, Y = np.meshgrid(g, g); B = inW((X + Y) % 1.0)
    ax.imshow(np.where(B, 1.0, np.nan), origin='lower', extent=[0, 1, 0, 1], cmap='Greens', vmin=0, vmax=3, alpha=.35, zorder=0, interpolation='nearest')
    for a, b in [(0, 1/3), (2/3, 1)]:
        ax.axvspan(a, b, color='#f3d9c9', alpha=.45, zorder=0, lw=0); ax.axhspan(a, b, color='#f3d9c9', alpha=.45, zorder=0, lw=0)
    ax.fill_between([0, 1], [0, 1], [0, 0], color='#dddddd', alpha=.85, zorder=1, lw=0)
    ax.add_patch(plt.Rectangle((1/3, 1/3), 1/3, 1/3, fill=False, ec='k', lw=2, zorder=4))
    ax.plot([0, 1], [0, 1], ls='--', c=GREY, lw=1.3, zorder=4)
    both = inW(fx) & inW(fy); one = inW(fx) ^ inW(fy); none = ~inW(fx) & ~inW(fy)
    for msk, c in ((both, BLUE), (one, ORG), (none, PUR)):
        ax.scatter(fx[msk], fy[msk], s=2.5, c=c, lw=0, zorder=3, rasterized=True)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect('equal')
    ax.set_xlabel('smaller of the two phases', fontsize=13); ax.set_ylabel('larger of the two phases', fontsize=13)
    ax.set_title(title, fontsize=11.5); ax.tick_params(labelsize=11)
    return both.mean(), one.mean(), none.mean()
fig, axs = plt.subplots(1, 2, figsize=(17, 9.6), dpi=110)
panel(axs[0], xl, yl, "U(1, 2): each term's pair on the folded square of the two summands' phases")
panel(axs[1], xr, yr, f"One decreasing sequence from a thick random initial set (L = 2000, p = 0.6), terms in (2²³, 2²⁴]:\n"
      f"frequency θ = {th:.5f}, the strongest: |Σ|/count = {s_seq:.4f}; one shuffled draw: {s_ctl:.4f}")
h = [Patch(fc='#7fbf7f', alpha=.5, label="band: the sum's phase lies in W (the middle third)"),
     Patch(fc='none', ec='k', lw=2, label='square W × W (middle third × middle third)'),
     Patch(fc='#f3d9c9', label="one summand outside the middle third (outliers' strips)"),
     Patch(fc='#dddddd', label='folded away (below the fold line)'),
     Line2D([], [], ls='--', c=GREY, label='fold line (the two phases equal)'),
     Line2D([], [], marker='o', ls='', c=BLUE, ms=5, label='both summands in W'),
     Line2D([], [], marker='o', ls='', c=ORG, ms=5, label='one summand outside W'),
     Line2D([], [], marker='o', ls='', c=PUR, ms=5, label='both outside W')]
fig.legend(handles=h, loc='lower center', ncol=4, fontsize=11, framealpha=.95)
fig.text(0.5, 0.075, f"Left: {len(rows):,} terms m in [1e5, 1e6]. Right: all {len(rows2):,} terms in (2²³, 2²⁴]. m = p + q with p < q (m's unique pair); each point at (smaller phase, larger phase).",
         ha='center', fontsize=10.5)
fig.tight_layout(rect=[0, 0.1, 1, 1])
for e in ('pdf', 'png'): fig.savefig(os.path.join(OUTD, f'fig_torus_5.{e}'), dpi=130, **({'metadata': {'CreationDate': None}} if e == 'pdf' else {}))
open(os.path.join(OUTD, 'fig5_caption_numbers.txt'), 'w').write(
 f"Right panel: sequence from grow.c world L=2000 p=0.6 seed=2000601, cap 2^24; terms in (2^23, 2^24]: {len(rows2)} (known answer oct 23 = 6162: identical).\n"
 f"Strongest frequency theta = {th:.8f}; max |sum exp(2 pi i theta m)|/count = {s_seq:.5f}\n"
 f"Shuffled control (same count, distinct integers uniform on (2^23, 2^24], seed 20260312): max |sum|/count = {s_ctl:.5f}\n"
 f"Scan: FFT at theta = k/2^24 (k >= 1, step 6e-8), theta >= 1e-6, top refined on a 4001-point local grid; theta -> 0 excluded (|sum|/count -> 1 trivially).\n"
 f"Evenness (8x8 cells of the unfolded (phase p, phase q) square): {json.dumps(stats)}\n")
