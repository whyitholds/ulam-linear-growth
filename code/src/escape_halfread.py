# halfread: per escape (and arm), density on half-doublings h = 2(J-2) .. 2(J+3)-1, as a ratio to its (L,p) TRACK
# (median of that cell's on-curve worlds at the same half-bin), the factor per half-doubling (ratio_h / ratio_{h-1}) and the
# raw d_h/d_{h-1} (the curve alone gives 2^(-0.24) = 0.85 per half-doubling); then the small-summand counts by octave.
import glob, re, statistics as st
def load(f):
    H = {}; O = {}; U = None
    for l in open(f):
        w = l.split()
        if w[0] == 'half': H[int(w[1])] = float(w[5])
        if w[0] == 'oct': O[int(w[1])] = (int(w[3]), int(w[5]), int(w[7]))   # K, born_small, distinct a<=L
        if w[0] == 'union': U = l.strip()
    return H, O, U
ON = {'2000_0.9': 'b1 b2 b3 b5 b6', '8000_0.4': 'b2 b3 b5 b6 b7', '8000_0.5': 'b2 b3 b6', '8000_0.9': 'b1 b2 b4 b5'}
def track(cell):
    L, p = cell.split('_'); fs = [glob.glob('half/w_L%s_p%s_%s_J*.txt' % (L, p, b))[0] for b in ON[cell].split()]
    Hs = [load(f)[0] for f in fs]; return {h: st.median(H[h] for H in Hs if h in H) for h in Hs[0]}
runs = [('w_L2000_p0.9_b4', 24), ('w_L8000_p0.4_b4', 20), ('w_L8000_p0.4_b1', 24), ('w_L8000_p0.5_b7', 23), ('w_L8000_p0.5_b4', 24),
        ('w_L8000_p0.5_b1', 27), ('w_L8000_p0.5_b5', 27), ('w_L8000_p0.9_b3', 27),
        ('w_L2000_p0.9_b1', 24), ('w_L8000_p0.4_b2', 24), ('w_L8000_p0.5_b2', 27), ('w_L8000_p0.9_b1', 27)]
for tag, J in runs:
    m = re.match(r'w_L(\d+)_p([\d.]+)_(b\d)', tag); cell = m[1] + '_' + m[2]; T = track(cell)
    H, O, U = load('half/%s_J%d.txt' % (tag, J)); arm = m[3] in ON[cell].split()
    hs = [h for h in range(2 * (J - 2), 2 * (J + 3)) if h in H]
    r = {h: H[h] / T[h] for h in hs}
    print('%s %s J=%d' % ('ARM' if arm else 'ESC', tag, J))
    print('  ratio to track:', ' '.join('%.1f:%.3f' % (h / 2, r[h]) for h in hs))
    print('  factor/half   :', ' '.join('%.1f:%.3f' % (h / 2, r[h] / r[h - 1]) for h in hs if h - 1 in r))
    print('  raw d_h/d_h-1 :', ' '.join('%.1f:%.3f' % (h / 2, H[h] / H[h - 1]) for h in hs if h - 1 in H))
    print('  octave: K / born-from-a<2L / distinct a<=L :', ' '.join('%d:%d/%d/%d' % (j, *O[j]) for j in range(J - 4, J + 3) if j in O))
    print('  ' + U)
