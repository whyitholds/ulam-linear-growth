"""The summand torus, two views: the flat map (the unit square, opposite edges glued) and the same torus in space.
An illustration with no data. The regions are exactly the patch W x W and the band {(x, y): {x + y} in W}, W = (1/3, 2/3)
(Lemma 2.2 of the note). Added in the third version (6 December 2026); the surface is rasterized, everything else is vector.
Usage: python3 fig_torus_views.py OUT.pdf [ELEV] [OFF] [FACE]"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

out = sys.argv[1]
ELEV = float(sys.argv[2]) if len(sys.argv) > 2 else 42.0   # elevation of the view, degrees
OFF = float(sys.argv[3]) if len(sys.argv) > 3 else 15.0    # turn of the tube's circle, degrees
FACE = float(sys.argv[4]) if len(sys.argv) > 4 else 0.69   # which phase x faces the viewer
CP, CB, CG, INK, MUT = '#2a6fdb', '#e8742c', '#e4e4e0', '#222222', '#555555'
W0, W1 = 1 / 3, 2 / 3
matplotlib.rcParams.update({'font.size': 8, 'pdf.fonttype': 42})

fig = plt.figure(figsize=(6.5, 3.0))
# left: the flat map
ax = fig.add_axes([0.075, 0.15, 0.36, 0.78])
ax.set_aspect('equal'); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
ax.add_patch(Rectangle((0, 0), 1, 1, facecolor=CG, edgecolor='none', zorder=0))
xs = np.linspace(0, 1, 801)
for c0 in (W0, 1 + W0):                       # the band: c0 < x + y < c0 + 1/3, cut by the square
    lo = np.clip(c0 - xs, 0, 1); hi = np.clip(c0 + (W1 - W0) - xs, 0, 1)
    ax.fill_between(xs, lo, hi, where=hi > lo, color=CB, linewidth=0, zorder=1)
ax.add_patch(Rectangle((W0, W0), W1 - W0, W1 - W0, facecolor=CP, edgecolor='none', zorder=2))
for xx in (0, 1):
    ax.plot([xx, xx], [0, 1], color=INK, lw=2.2, zorder=5, clip_on=False, solid_capstyle='butt')
for yy in (0, 1):
    ax.plot([0, 1], [yy, yy], color=INK, lw=2.2, ls=(0, (3, 2)), zorder=5, clip_on=False)
ticks = [0, W0, W1, 1]; lab = ['0', '1/3', '2/3', '1']
ax.set_xticks(ticks); ax.set_xticklabels(lab); ax.set_yticks(ticks); ax.set_yticklabels(lab)
ax.tick_params(length=0, colors=MUT, pad=3)
for s in ax.spines.values(): s.set_visible(False)
ax.set_xlabel('phase $x$ of one summand', color=INK, labelpad=3)
ax.set_ylabel('phase $y$ of the other', color=INK, labelpad=3)
ax.text(0.5, 0.5, 'patch', ha='center', va='center', color='white', zorder=6)
ax.text(0.19, 0.31, 'band', ha='center', va='center', color=INK, rotation=-45, zorder=6)
ax.text(0.81, 0.69, 'band', ha='center', va='center', color=INK, rotation=-45, zorder=6)
# right: the same surface in space
ax3 = fig.add_axes([0.45, -0.02, 0.56, 1.04], projection='3d'); ax3.set_axis_off()
R, r = 2.2, 1.0; nu, nv = 721, 481
x = np.linspace(0, 1, nu); y = np.linspace(0, 1, nv); X, Y = np.meshgrid(x, y, indexing='ij')
U = 2 * np.pi * (X - FACE) - np.pi / 2
V = 2 * np.pi * (Y - 0.5) + np.radians(OFF)
PX = (R + r * np.cos(V)) * np.cos(U); PY = (R + r * np.cos(V)) * np.sin(U); PZ = r * np.sin(V)
xc = (X[:-1, :-1] + X[1:, 1:]) / 2; yc = (Y[:-1, :-1] + Y[1:, 1:]) / 2; s = (xc + yc) % 1.0
col = np.empty(xc.shape + (3,)); col[:] = matplotlib.colors.to_rgb(CG)
col[(s > W0) & (s < W1)] = matplotlib.colors.to_rgb(CB)
col[(xc > W0) & (xc < W1) & (yc > W0) & (yc < W1)] = matplotlib.colors.to_rgb(CP)
ink = matplotlib.colors.to_rgb(INK)
col[(xc < 0.005) | (xc > 0.995)] = ink                                   # the circle x = 0 (solid)
col[((yc < 0.009) | (yc > 0.991)) & ((xc * 36) % 1.0 < 0.6)] = ink      # the circle y = 0 (dashed)
Uc = (U[:-1, :-1] + U[1:, 1:]) / 2; Vc = (V[:-1, :-1] + V[1:, 1:]) / 2
nrm = np.stack([np.cos(Vc) * np.cos(Uc), np.cos(Vc) * np.sin(Uc), np.sin(Vc)], axis=-1)
lgt = np.array([0.25, -0.55, 0.80]); lgt = lgt / np.linalg.norm(lgt)
col = np.clip(col * (0.62 + 0.38 * np.clip(nrm @ lgt, 0, 1))[..., None], 0, 1)
surf = ax3.plot_surface(PX, PY, PZ, facecolors=col, rstride=1, cstride=1, linewidth=0, antialiased=False, shade=False)
surf.set_rasterized(True)
ax3.view_init(elev=ELEV, azim=-90); ax3.set_box_aspect((1, 1, 0.42)); lim = R + r
ax3.set_xlim(-lim, lim); ax3.set_ylim(-lim, lim); ax3.set_zlim(-r * 1.3, r * 1.3)
ax3.set_proj_type('persp', focal_length=0.9)
fig.savefig(out, dpi=300, facecolor='white')
print('wrote', out)
