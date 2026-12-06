"""Figure 4 of the note (the strip: phase of n against n, n <= 2000, U(1, 2) left and U(5, 7) right) and its six counts.
The data from the package's generator: $ULAM_BITS/u1_2.bits (ugen 1 2 N, any N >= 2000) and $ULAM_BITS/u5_7.bits (ugen 5 7 2097152), cut at n <= 2000.
Frequencies: U(1, 2) the twelve-digit decimal printed in the note (an input, taken as given); U(5, 7) the one read from the terms by
u57_fig3.py (theta57.txt in $ULAM_FIGS, a full double), NOT typed in.
usage: python3 u57_strip.py [--shift X] [--drop I] [--nogate]
  --shift X: theta57 + X (RED);  --drop I: term number I of U(5, 7) removed (RED); --nogate: do not stop at the rule gate (to print the counts of the RED)
writes $ULAM_FIGS/fig_strip_n2000_two.{pdf,png}; prints the six counts, the classes and the outside terms (compared with ref_u57_strip_counts.txt)"""
import os, sys, hashlib
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
BITS = os.environ.get('ULAM_BITS', './bits'); OUTD = os.environ.get('ULAM_FIGS', '.')
SHIFT = float(sys.argv[sys.argv.index('--shift') + 1]) if '--shift' in sys.argv else 0.0
DROP = int(sys.argv[sys.argv.index('--drop') + 1]) if '--drop' in sys.argv else None
NN = 2000
TH12 = 0.409258580317                                   # the note's printed frequency of the classical start (given)
TH57 = float(open(os.path.join(OUTD, 'theta57.txt')).readline()) + SHIFT      # read from the terms by u57_fig3.py
def terms(a, b):
    bits = np.unpackbits(np.fromfile(os.path.join(BITS, f'u{a}_{b}.bits'), dtype=np.uint8), bitorder='little')[:NN + 1]
    return np.flatnonzero(bits).astype(np.int64)
mem12 = terms(1, 2); mem57 = terms(5, 7)
if DROP is not None: mem57 = np.delete(mem57, DROP)

def rule_failures(mem, b):                 # every n = b+1..NN is a term iff exactly one representation as a sum of two distinct terms
    isM = np.zeros(NN + 1, bool); isM[mem] = True; cnt = np.zeros(NN + 1, int)
    for i, p in enumerate(mem):
        q = mem[i + 1:]; q = q[p + q <= NN]; cnt[p + q] += 1
    n = np.arange(NN + 1); return int(((n > b) & (isM != (cnt == 1))).sum())
def world(mem, TH):
    isM = np.zeros(NN + 1, bool); isM[mem] = True
    cnt = np.zeros(NN + 1, int)
    for i, p in enumerate(mem):
        q = mem[i + 1:]; q = q[p + q <= NN]; cnt[p + q] += 1
    two = np.array([n for n in range(1, NN + 1) if not isM[n] and cnt[n] == 2])
    oth = np.array([n for n in range(1, NN + 1) if not isM[n] and cnt[n] != 2])
    return mem, two, oth, TH
phase = lambda n, TH: (np.asarray(n, np.float64) * TH) % 1.0
inmid = lambda ph: (ph > 1 / 3) & (ph < 2 / 3)
for nm, mem, b in (('U(1,2)', mem12, 2), ('U(5,7)', mem57, 7)):
    f = rule_failures(mem, b); print(f'{nm}: rule gate (every n in ({b}, {NN}] a term iff exactly one representation): failures {f}')
    if f and '--nogate' not in sys.argv: sys.exit('RULE GATE FAILED')
W12 = world(mem12, TH12); W57 = world(mem57, TH57)

COLM, COLT, COLO, GREEN = '#d62728', '#ff8c1a', '#8f98a3', '#1a7f37'
def strip_panel(ax, W, title):
    mem, two, oth, TH = W
    for ph in (1 / 3, 2 / 3): ax.axhline(ph, c=GREEN, lw=1.6, zorder=1)
    for ns_, c, ms, al, z in ((oth, COLO, 4, .45, 2), (two, COLT, 7, .9, 3), (mem, COLM, 9, .95, 4)):
        ax.scatter(ns_, phase(ns_, TH), s=ms, c=c, lw=0, zorder=z, alpha=al)
    ax.set_xlim(0, NN + 20); ax.set_ylim(-0.02, 1.02); ax.set_xlabel('n'); ax.set_ylabel('phase')
    ax.set_yticks([0, 1 / 3, 1 / 2, 2 / 3, 1]); ax.set_yticklabels(['0', '1/3', '1/2', '2/3', '1'])
    ax.set_title(title, fontsize=12)
fig, axs = plt.subplots(1, 2, figsize=(17, 6.2), dpi=110)
strip_panel(axs[0], W12, 'U(1, 2), n ≤ %d: frequency θ = 0.409258580317' % NN)
strip_panel(axs[1], W57, 'U(5, 7), n ≤ %d: frequency θ = %.10f' % (NN, TH57))
h = [Line2D([], [], marker='o', ls='', c=COLM, ms=6, label='terms'),
     Line2D([], [], marker='o', ls='', c=COLT, ms=6, label='integers with exactly two representations'),
     Line2D([], [], marker='o', ls='', c=COLO, ms=4, label='the other integers (none, or three or more)'),
     Line2D([], [], c=GREEN, lw=1.6, label='the two ends of the middle third (phases 1/3 and 2/3)')]
fig.legend(handles=h, loc='lower center', ncol=4, fontsize=10.5, framealpha=.95)
fig.subplots_adjust(left=0.05, right=0.99, top=0.93, bottom=0.12, wspace=0.12)
os.makedirs(OUTD, exist_ok=True)
for e in ('pdf', 'png'): fig.savefig(os.path.join(OUTD, f'fig_strip_n2000_two.{e}'), dpi=130, **({'metadata': {'CreationDate': None}} if e == 'pdf' else {}))

# ---- the six counts (terms n <= 2000; integers of 1..2000 in the middle third; terms inside; terms outside), the classes, the outside terms
for nm, W in (('U(1,2)', W12), ('U(5,7)', W57)):
    mem, two, oth, TH = W
    ph = phase(mem, TH); mi = int(inmid(ph).sum()); allmid = int(inmid(phase(np.arange(1, NN + 1), TH)).sum())
    print(f'{nm} terms {len(mem)} | middle third: integers {allmid}, terms inside {mi} of {len(mem)}, terms outside {len(mem) - mi}'
          f' | exactly two representations {len(two)}, other integers {len(oth)}')
    out = ', '.join(str(int(v)) for v in mem[~inmid(ph)])
    if nm == 'U(1,2)':   # the classical start: the list itself is not printed, only its sha256 (the figure shows the points)
        print(f'{nm} terms outside the middle third: sha256 of the comma-separated list ' + hashlib.sha256(out.encode()).hexdigest())
    else:
        print(f'{nm} terms outside the middle third: ' + out)
