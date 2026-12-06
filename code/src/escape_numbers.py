# escape_numbers.py -- NEW in the package: the numbers of Section 5 (leaving the curve unaided) that the note reads off the outputs
# of the escape runs: depart.py's table (tolerance 0.03 and 0.05), fate3.py's curve U, the stored runs out/w_*.txt, and the readers'
# outputs anat/*.onset.txt (the line's strength A by doubling, escaper and decreasing siblings), anat/*.D.txt (the two that never
# joined), anat/*.[AB].txt (anat.py's PERIOD lines), anat/*.surv.txt (survivors.py), half/*_J*.txt (halfc's small summands by
# doubling, for the eight departures). It computes nothing about the sequences.
# usage (cwd = the escape folder layout): python3 escape_numbers.py DEPART_003 DEPART_005 FATE3
import sys, re, glob, math
def dep(f):
    D, H = {}, {}
    for l in open(f):
        m = re.match(r'L(\d+)\s+p(\S+)\s+b(\d+)\s+depart@(\S+)\s+top(\d+)\s+onU-before:(\S+)', l)
        if m: D['w_L%s_p%s_b%s' % m.group(1, 2, 3)] = (None if m[4] == 'None' else int(m[4]), int(m[5]), m[6]); continue
        m = re.match(r'L(\d+) p(\S+) \(\d+ worlds\): (.*)', l)
        if m:
            for t in m[3].split(): j, a = t.split(':'); x, y = a.split('/'); H.setdefault(int(j), [0, 0]); H[int(j)][0] += int(x); H[int(j)][1] += int(y)
    return D, H
D3, H3 = dep(sys.argv[1]); D5, H5 = dep(sys.argv[2])
R3 = {}
for l in open(sys.argv[1]):
    m = re.match(r'L(\d+)\s+p(\S+)\s+b(\d+)\s+depart@.*ratios-to-track:(.*)', l)
    if m: R3['w_L%s_p%s_b%s' % m.group(1, 2, 3)] = {int(a): float(b) for a, b in (x.split(':') for x in m[4].split())}
U = {int(a): float(b) for a, b in (t.split(':') for t in open(sys.argv[3]).readline().split()[1:] if ':' in t)}
first = min(J for J, _, _ in D3.values() if J is not None)
never = sorted(t for t, (J, _, _) in D3.items() if J == first); left = sorted(t for t, (J, _, _) in D3.items() if J is not None and J > first)
print('(a) %d sets; never joined the track (departure at the first doubling read, 2^%d): %d %s' % (len(D3), first, len(never), ' '.join(never)))
print('    of the other %d, left the track: %d; of these never within 3 per cent of U: %d (%s)' % (len(D3) - len(never), len(left),
      sum(D3[t][2] == 'never' for t in left), ' '.join(t for t in left if D3[t][2] == 'never')))
print('    departures / on the track entering, pooled over (L, p): ' + '  '.join('2^%d: %d/%d' % (j, *H3[j]) for j in sorted(H3)))
on24 = H3[24][1]; dep_after = sum(H3[j][0] for j in H3 if j >= 24)
print('    on the track entering 2^24: %d; still on it at 2^30: %d' % (on24, on24 - dep_after))
sh = [abs(D5[t][0] - D3[t][0]) for t in D3 if D3[t][0] is not None and D5[t][0] is not None]
print('    tolerance 0.05 against 0.03: departures %d against %d, never joined %d; the largest shift of a departure %d doubling(s); pooled departures per doubling at 0.05: %s'
      % (sum(1 for t in D5 if D5[t][0] is not None and D5[t][0] > first), len(left), sum(1 for t in D5 if D5[t][0] == first), max(sh),
         '  '.join('2^%d: %d/%d' % (j, *H5[j]) for j in sorted(H5))))
print('(b) the line: 1/theta* in units of L')
inv = []
for f in sorted(glob.glob('anat/*.onset.txt')):
    l = open(f).readline(); t = l.split()[0]; L = int(re.search(r'_L(\d+)_', t)[1]); x = float(re.search(r'1/theta\*=([\d.]+)', l)[1]); inv.append(x / L)
    print('    %-18s %.3f L' % (t, x / L))
for t in never:
    l = [x for x in open('anat/%s.D.txt' % t)][-1]; L = int(re.search(r'_L(\d+)_', t)[1]); x = float(re.search(r'\(1/theta ([\d.]+)\)', l)[1]); inv.append(x / L)
    print('    %-18s %.3f L (never joined)' % (t, x / L))
print('    range %.3f .. %.4f L' % (min(inv), max(inv)))
print('(c) the strength A of that line by doubling (onset.py; z = A sqrt(K), a random set gives z of order 1 to 2.5 in this search)')
esib, eesc, nA, nz, stall, lead, m2, m1, m0, top = [], [], [], [], [], [], [], [], [], []
for f in sorted(glob.glob('anat/*.onset.txt')):
    rows = {}
    for l in open(f):
        m = re.match(r'j=(\d+)\s+(.*)', l)
        if m: rows[int(m[1])] = [(c.split()[0], re.search(r'A=([\d.]+) z=([\d.]+)', c)) for c in m[2].split('|')]
    esc = rows[min(rows)][0][0]; J = D3['w_' + esc][0]
    A = {j: float(r[0][1][1]) for j, r in rows.items() if r[0][1]}
    eesc += [A[j] for j in range(17, 22) if j < J - 2]
    for k in range(1, len(rows[min(rows)])):
        S = {j: (float(r[k][1][1]), float(r[k][1][2])) for j, r in rows.items() if r[k][1]}
        esib += [S[j][0] for j in range(17, 22) if j in S]
        ja = [j for j in S if j >= 17 and all(S[i][0] <= 0.03 for i in S if i >= j)]; jz = [j for j in S if j >= 17 and all(S[i][1] <= 3.0 for i in S if i >= j)]
        nA += ja[:1] and [min(ja)]; nz += jz[:1] and [min(jz)]
        print('    sibling %-16s of %-16s A on 2^17 .. 2^21: %s; A <= 0.03 from 2^%s on, z <= 3 from 2^%s on' % (rows[min(rows)][k][0], esc, ' '.join('%.3f' % S[j][0] for j in range(17, 22) if j in S),
              min(ja) if ja else '-', min(jz) if jz else '-'))
    jm = min((j for j in A if 17 <= j < J), key=lambda j: A[j]); stall.append(A[jm]); lead.append(J - jm)
    m2.append(A[J - 2]); m1.append(A[J - 1]); m0.append(A[J]); top.append(A[max(A)])
    print('    %-16s J=%d  min over 2^17 .. J %.3f at 2^%d (%d before J)  J-2 %.3f  J-1 %.3f  J %.3f  top (2^%d) %.3f' % (esc, J, A[jm], jm, J - jm, A[J - 2], A[J - 1], A[J], max(A), A[max(A)]))
print('    2^17 .. 2^21: siblings %.3f .. %.3f; escapers before J-2 %.3f .. %.3f; siblings at noise from 2^%d .. 2^%d (A <= 0.03), 2^%d .. 2^%d (z <= 3)'
      % (min(esib), max(esib), min(eesc), max(eesc), min(nA), max(nA), min(nz), max(nz)))
print('    escapers: the minimum %.3f .. %.3f, %d .. %d doublings before J; J-2 %.3f .. %.3f; J-1 %.3f .. %.3f; at J %.3f .. %.3f; top %.3f .. %.3f'
      % (min(stall), max(stall), min(lead), max(lead), min(m2), max(m2), min(m1), max(m1), min(m0), max(m0), min(top), max(top)))
print('(d) the departures settled: density on the top doubling over U at J, and the local exponent on the last two doublings')
rat, alp, trk = [], [], []
for t in left:
    o = {int(l.split()[1]): int(l.split()[2]) for l in open('out/%s.txt' % t) if l.startswith('oct ')}
    d = {j: o[j] / 2 ** j for j in o}; T = max(d); J = D3[t][0]
    a = [1 + math.log2(d[j] / d[j - 1]) for j in (T - 1, T)]; rat.append(d[T] / U[J]); alp += a; trk.append(d[T] / (d[J] / R3[t][J]))
    print('    %-18s J=%d top 2^%d  d %.3e  / U_J %.3f  / track_J %.3f   alpha %.3f %.3f' % (t, J, T + 1, d[T], d[T] / U[J], trk[-1], a[0], a[1]))
print('    over U_J %.2f .. %.2f; over the track at J %.2f .. %.2f; alpha on the last two doublings %.3f .. %.3f, on the last one %.3f .. %.3f' % (min(rat), max(rat), min(trk), max(trk), min(alp), max(alp), min(alp[1::2]), max(alp[1::2])))
b = [(t, alp[2 * i]) for i, t in enumerate(left)]
print('    the doubling before the last: %.3f .. %.3f, below 1 in %d of %d (%s)' % (min(x for _, x in b), max(x for _, x in b), sum(x < 1 for _, x in b), len(b),
      ', '.join('%s %.3f' % (t, x) for t, x in b if x < 1)))
fl, fb = [], []
for t in left:
    J = D3[t][0]; O = {int(m[1]): (int(m[2]), int(m[3])) for m in (re.match(r'oct (\d+) K \d+ born_small (\d+) distinct_a_leL (\d+) ', l) for l in open('half/%s_J%d.txt' % (t, J))) if m}
    T = max(O); fb.append(O[T][0] / O[J][0]); fl.append(O[T][1] / O[J][1])
print('    from J to the top doubling (half/*_J*.txt): distinct_a_leL (the distinct summands a <= L) by a factor %.2f .. %.2f (rises in %d of %d);'
      ' born_small (the terms with a summand a < 2L) by %.1f .. %.1f' % (min(fl), max(fl), sum(x > 1 for x in fl), len(fl), min(fb), max(fb)))
print('(e) anat.py PERIOD lines (the best lag on the top window; share of members m in its first half with m + P a member)')
for f in sorted(glob.glob('anat/*.[AB].txt')):
    for l in open(f):
        if 'PERIOD' in l:
            m = re.search(r'^(\S+) PERIOD .* best lag P=(\d+) .* share\(m\+P member \| m in first half\) ([\d.]+)', l); print('    %-18s P=%s share %s' % m.groups())
print('(f) survivors.py at 2^29: band and global maxima')
z = [(float(re.search(r'band max A=([\d.]+) z=([\d.]+)', l)[2]), float(re.search(r'global max A=([\d.]+) z=([\d.]+)', l)[2]), float(re.search(r'band max A=([\d.]+)', l)[1]), float(re.search(r'global max A=([\d.]+)', l)[1]))
     for f in sorted(glob.glob('anat/*.surv.txt')) for l in open(f) if 'band max' in l and ' j=29 ' in l]
print('    %d sets: band z %.2f .. %.2f, global z %.2f .. %.2f, A %.4f .. %.4f' % (len(z), min(x[0] for x in z), max(x[0] for x in z), min(x[1] for x in z), max(x[1] for x in z),
      min(min(x[2], x[3]) for x in z), max(max(x[2], x[3]) for x in z)))
zu = [(float(re.search(r'band max A=([\d.]+) z=([\d.]+)', l)[2]), float(re.search(r'global max A=([\d.]+) z=([\d.]+)', l)[2]), float(re.search(r'band max A=([\d.]+)', l)[1]), float(re.search(r'global max A=([\d.]+)', l)[1]))
      for f in sorted(glob.glob('anat/*.surv.txt')) if not f.endswith('_cut.surv.txt') for l in open(f) if 'band max' in l and ' j=29 ' in l]
cut = [f[len('anat/'):-len('.surv.txt')] for f in sorted(glob.glob('anat/*_cut.surv.txt'))]
print('    of them the %d uncut sets still on the track: band z %.2f .. %.2f, global z %.2f .. %.2f, A %.4f .. %.4f; the other %d are the cut sets %s' % (len(zu),
      min(x[0] for x in zu), max(x[0] for x in zu), min(x[1] for x in zu), max(x[1] for x in zu), min(min(x[2], x[3]) for x in zu), max(max(x[2], x[3]) for x in zu),
      len(z) - len(zu), ', '.join(cut)))
