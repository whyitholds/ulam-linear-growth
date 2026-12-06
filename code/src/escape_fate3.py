# fate3: per world, d_j / U_j by octave, U = the decreasing curve of the note, rebuilt exactly as src/grow_fates.py builds it
# (median over growA's L=2000 decaying worlds for j=19..28; j=29 from growA/out/t_p06.txt).
# 'on' at j = |d_j/U_j - 1| <= tol. Escape = the first octave off (and above) after >= 3 octaves on.
import glob, re, sys, statistics as st
G = '../growA/'
sys.path.insert(0, 'code'); from read import read, dens
DG = {f: dens(read(f)[1], 11) for f in glob.glob(G + 'out/w_*.txt') + [G + 'out/t_p06.txt']}
ref = [f for f in DG if ('L2000' in f or 't_p06' in f) and 28 in DG[f] and DG[f][28] < 1.5e-4]
U = {j: st.median(DG[f][j] for f in ref) for j in range(19, 29)}; U[29] = DG[G + 'out/t_p06.txt'][29]
def fate(d, tol):
    js = [j for j in sorted(U) if j in d]; on = [j for j in js if abs(d[j] / U[j] - 1) <= tol]
    run = 0; esc = None
    for j in js:
        if j in on: run += 1
        elif run >= 3 and d[j] > U[j]: esc = j; break
        elif run >= 3: esc = j; break
    top = max(d)
    if esc: return 'ESCAPE@%d' % esc, on
    if not on: return 'never-on(top %d)' % top, on
    if top in on or (top not in U): return 'curve(on %d..%d)' % (min(on), max(on)), on
    return 'other', on
if __name__ == '__main__':
    tol = float(sys.argv[1]) if len(sys.argv) > 1 else 0.03
    print('U:', ' '.join('%d:%.3e' % (j, U[j]) for j in sorted(U)), 'from', len(ref), 'ref worlds')
    for f in sorted(glob.glob('out/w_*.txt')):
        h, o = read(f); d = dens(o, 19); fa, on = fate(d, tol)
        print('%-28s %-22s' % (f[4:-4], fa), ' '.join('%d:%.3f' % (j, d[j] / U[j]) for j in sorted(d) if j in U))
