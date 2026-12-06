# fig1: density by doubling, dense initial sets (s = 1 and s = 2), each sequence beside the 1971 recursion run from its own basis.
# fig2: the run cut — density by doubling for cut lengths 3, 5, 8, 12 and uncut, two bases; the full run [1, 2000] dashed.
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
def oc(f): return {int(l.split()[1]): float(l.split()[2]) for l in open(f) if l.startswith('oct ')}
def curve(o, jmin, jmax=99): js = [j for j in sorted(o) if jmin <= j <= jmax and o[j] > 0]; return [2 ** (j + 1) for j in js], [o[j] / 2 ** j for j in js]
INK, MUTED, GRID = '#1f1f1e', '#6b6a63', '#e4e3dd'
def style(ax, title):
    ax.set_xscale('log', base=2); ax.set_yscale('log'); ax.grid(True, which='major', color=GRID, lw=0.6); ax.set_axisbelow(True)
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'): ax.spines[s].set_color(MUTED)
    from matplotlib.ticker import LogLocator, FuncFormatter
    ax.yaxis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5))); ax.yaxis.set_minor_locator(LogLocator(base=10, subs=()))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: '%g' % v))
    ax.tick_params(colors=MUTED, labelsize=8); ax.set_title(title, fontsize=10, color=INK, loc='left')
    ax.set_xlabel('height N  (doubling (N/2, N])', fontsize=9, color=INK); ax.set_ylabel('terms per integer on (N/2, N]', fontsize=9, color=INK)
CAT = {'p06b1': ('#2a78d6', 'p = 0.6, initial set 1'), 'p06b2': ('#eb6834', 'p = 0.6, initial set 2'), 'p09b1': ('#1baf7a', 'p = 0.9, initial set 1'), 'p09b2': ('#6250d6', 'p = 0.9, initial set 2')}
fig, axs = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
for ax, s in zip(axs, (1, 2)):
    for k, (col, lab) in CAT.items():
        x, y = curve(oc('out/a2/s%d_%s.txt' % (s, k)), 12); ax.plot(x, y, color=col, lw=2, marker='o', ms=3.5, label=lab + ' (sequence)')
        x, y = curve(oc('out/a2/model_s%d_%s.txt' % (s, k)), 12, 22); ax.plot(x, y, color=col, lw=1.5, ls='--', label=lab + ' (1971 recursion)')
    style(ax, '(%s) exactly-%d rule, random initial set on [1, 2000]' % ('ab'[s - 1], s))
axs[0].legend(fontsize=7, frameon=False, ncol=1, loc='lower left')
fig.tight_layout(); fig.savefig('fig1_dense_vs_1971.png', dpi=150, facecolor='white')
RAMP = [('3', '#86b6ef'), ('5', '#5598e7'), ('8', '#2a78d6'), ('12', '#1c5cab'), ('0', '#0d366b')]
fig, axs = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
for ax, (tag, title) in zip(axs, (('p90_b2', '(a) p = 0.9, initial set 2 (seed 7000090002; uncut longest run 59)'), ('p60_b4', '(b) p = 0.6, initial set 4 (seed 7000060004; uncut longest run 15)'))):
    for k, col in RAMP:
        x, y = curve(oc('out/a3/%s_k%s.txt' % (tag, k)), 12); ax.plot(x, y, color=col, lw=2, marker='o', ms=3.5, label='uncut' if k == '0' else 'runs cut to <= %s' % k)
    x, y = curve(oc('out/a3/all_k0.txt'), 12); ax.plot(x, y, color=MUTED, lw=1.5, ls='--', label='all of [1, 2000] (regular, 2/2001)')
    style(ax, title)
axs[0].legend(fontsize=7.5, frameon=False, loc='lower left')
fig.tight_layout(); fig.savefig('fig2_run_cut.png', dpi=150, facecolor='white')
print('ok')
