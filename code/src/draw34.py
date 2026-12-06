import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from torus_common import *
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Patch
from matplotlib.lines import Line2D
OUTD = os.environ.get('ULAM_FIGS', '.')
BLUE, ORG, GREY = '#2b5d8a', '#d9622b', '#555555'
T = TWO64
# ---------- figure 4: U(13,17)
M = load_bits(13, 17); k = np.flatnonzero(M); k = k[(k >= 10**6) & (k <= 10**7)]
l1, l2 = LINES[(13, 17)]
x = P(k, l1).astype(np.float64) / T; y = P(k, l2).astype(np.float64) / T
d = np.abs(x - .5) + np.abs(y - .5)
print('U(13,17) members', len(k), 'inside diamond', (d < 1/3).mean(), 'max inside-out', d.max())
fig, ax = plt.subplots(figsize=(8.6, 9), dpi=110)
ax.scatter(x, y, s=0.5, c=BLUE, lw=0, rasterized=True, zorder=1)
ax.add_patch(Polygon([(.5+1/3, .5), (.5, .5+1/3), (.5-1/3, .5), (.5, .5-1/3)], closed=True, fill=False, ec=ORG, lw=2.2, zorder=3))
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect('equal')
ax.set_xlabel('phase at the first frequency', fontsize=14); ax.set_ylabel('phase at the second frequency', fontsize=14)
ax.set_title(f'U(13, 17) on its two-frequency torus, with the diamond D ({(d < 1/3).mean()*100:.2f} % of the terms inside)', fontsize=12)
ax.tick_params(labelsize=12)
ax.legend(handles=[Line2D([], [], marker='o', ls='', c=BLUE, ms=5, label=f'terms in [1e6, 1e7] ({len(k):,})'),
                   Line2D([], [], c=ORG, lw=2.2, label='|x − ½| + |y − ½| < ⅓')], loc='upper center', bbox_to_anchor=(0.5, -0.09), ncol=2, fontsize=11)
fig.tight_layout()
for e in ('pdf', 'png'): fig.savefig(os.path.join(OUTD, f'fig_torus_4.{e}'), dpi=130, **({'metadata': {'CreationDate': None}} if e == 'pdf' else {}))
