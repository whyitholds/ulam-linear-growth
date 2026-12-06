# A2 summary: per world — density at the top complete octaves, alpha, c readers, late+late representation counts
# (integers vs members), the independence ratio (measured r / model E at non-members; E at members), the line /
# residue reads with the arm, the share of members whose pairs are all late+late, and the world against the
# 1971 recursion run from its own basis (model_<name>.txt; ratio by doubling; the height from which it leaves).
import glob, math, os, sys
def parse(f):
    W = {'oct': {}, 'rep': {}, 'head': None, 'four': None}
    for l in open(f):
        w = l.split()
        if not w: continue
        if w[0] == 'world': W['head'] = w
        elif w[0] == 'oct': W['oct'][int(w[1])] = float(w[2])
        elif w[0] == 'rep':
            j = int(w[1]); v = w
            W['rep'][j] = dict(nI=int(v[3]), rI=float(v[4]), rllI=float(v[5]), eI=float(v[6]), nN=int(v[8]), rN=float(v[9]), rllN=float(v[10]),
                               eN=float(v[11]), nM=int(v[13]), rM=float(v[14]), rllM=float(v[15]), eM=float(v[16]), allLL=float(v[18]), pairsLL=float(v[20]))
        elif w[0] == 'fourier': W['four'] = l.strip()
    return W
def pm(f):
    M = {'oct': {}, 'lam': {}}
    if not os.path.exists(f): return None
    for l in open(f):
        w = l.split()
        if w[0] in ('oct', 'lam'): M[w[0]][int(w[1])] = float(w[2])
    return M
names = sys.argv[1:] or sorted(os.path.basename(f)[:-4] for f in glob.glob('out/a2/s*.txt'))
for n in names:
    W = parse('out/a2/%s.txt' % n); h = W['head']; L = int(h[8]); nb = int(h[10]); nm = int(h[-1])
    if nm <= nb + 5: print('%-16s DIES: members %d, basis %d' % (n, nm, nb)); continue
    js = sorted(j for j in W['oct'] if 2 ** j >= 2 * L and j >= 6); J = js[-1]
    d = {j: W['oct'][j] / 2 ** j for j in js}
    al = lambda j: 1 + math.log2(d[j] / d[j - 1]) if d.get(j - 1, 0) > 0 and d[j] > 0 else float('nan')
    N = 1.5 * 2 ** J
    print('%-16s s=%s %s top 2^%d  d: %s  alpha_last2 %.3f %.3f  rho*sqrtN %.3f  rho*sqrt(N/lnN) %.4f' % (n, h[2], h[4], J + 1,
          ' '.join('%.3e' % d[j] for j in js[-3:]), al(J - 1), al(J), d[J] * math.sqrt(N), d[J] * math.sqrt(N / math.log(N))))
    R = W['rep']; rj = sorted(R)
    if rj:
        print('    LL reps of an integer by doubling: ' + ' '.join('%d:%.3g' % (j, R[j]['rllI']) for j in rj[-6:]) +
              ' | of a MEMBER: ' + ' '.join('%d:%.3g' % (j, R[j]['rllM']) for j in rj[-6:]))
        t = R[rj[-1]]
        print('    top rep octave %d: r_int %.4g  E_int %.4g  ratio r/E at NON-members %.3f (n=%d)  at members r=%.3g E=%.4g ratio %.4f  share members all-LL %.3f  pairs LL %.3f'
              % (rj[-1], t['rI'], t['eI'], t['rN'] / t['eN'] if t['eN'] > 0 else float('nan'), t['nN'], t['rM'], t['eM'], t['rM'] / t['eM'] if t['eM'] > 0 else float('nan'), t['allLL'], t['pairsLL']))
    print('    ' + (W['four'] or 'no fourier').replace('fourier ', ''))
    M = pm('out/a2/model_%s.txt' % n)
    if M:
        mj = [j for j in js if j in M['oct'] and M['oct'][j] > 0]
        if not mj or M['oct'][mj[-1]] < 1e-6 * 2 ** mj[-1]:
            print('    model: the recursion from this basis DIES (expected members per octave above 2^10: %s)' % ' '.join('%.1e' % M['oct'][j] for j in sorted(M['oct']) if 10 <= j <= 21 and j % 3 == 1)); continue
        rat = {j: W['oct'][j] / M['oct'][j] for j in mj}
        leave = None
        for j in mj:
            if all(abs(rat[k] - 1) > 0.10 for k in mj if k >= j): leave = j; break
        print('    world/model by doubling: ' + ' '.join('%d:%.3f' % (j, rat[j]) for j in mj[-9:]) + '  | leaves (>10%% for good) from 2^%s' % leave +
              '  | model d at 2^%d: %.3e  model lam %.2f' % (mj[-1] + 1, M['oct'][mj[-1]] / 2 ** mj[-1], M['lam'].get(mj[-1], float('nan'))))
