# analyze.py JOBFILE OUT.jsonl  — for each job (name p b k fate): regenerate (code/gen), gate vs A3 octave counts, spectrum of last full octave,
# controls, matches, initial-set Fourier coefficient. Bit-arrays (member lists) deleted by the caller at the end.
import sys, os, json, subprocess, math, re
import numpy as np
from scipy.optimize import minimize_scalar
A3 = '../growA/out/a3/'
L = 2000
TH0 = 1/(1.13*L)
def a3info(name):
    h = None; oc = {}
    for l in open(A3 + name + '.txt'):
        w = l.split()
        if w[0] == 'world': h = dict(zip(w[1::2], w[2::2]))
        elif w[0] == 'oct': oc[int(w[1])] = int(w[2])
    return h, oc
def gen(name, E):
    h, oc = a3info(name)
    bs = h['basis']; seed = h['seed']
    pre = 'w/' + name
    out = subprocess.run(['nice', '-n', '19', 'code/gen', bs, seed, str(E), '0', pre], capture_output=True, text=True).stdout
    mine = {int(l.split()[1]): int(l.split()[2]) for l in out.splitlines() if l.startswith('oct')}
    gate = all(mine[j] == oc[j] for j in mine)
    return pre, mine, gate, h
def rho_profile(N, cnt, thin, n0):
    # density profile over the octave positions 0..N-1
    if not thin: return np.full(N, cnt / N)
    return None
def power_peak(ind, n0, N, band, cnt, rho_fun):
    pass
def dense_eval(x, th, chunk=1<<22):
    s = 0j
    for a in range(0, len(x), chunk):
        n = np.arange(a, min(a + chunk, len(x)))
        s += np.dot(x[a:a+chunk], np.exp(-2j*np.pi*th*n))
    return s
class Seq:
    """members of the octave (positions 0..N-1) minus a density profile (constant, or 4-block piecewise linear for thin)"""
    def __init__(self, pos, N, thin):
        self.pos = pos; self.N = N; self.cnt = len(pos); self.thin = thin
        if thin:
            nb = 4; edges = np.linspace(0, N, nb + 1).astype(int)
            dens = np.array([np.sum((pos >= edges[i]) & (pos < edges[i+1])) / (edges[i+1]-edges[i]) for i in range(nb)])
            cen = (edges[:-1] + edges[1:]) / 2
            self.rho = np.interp(np.arange(N), cen, dens)
            self.rho *= self.cnt / self.rho.sum()
        else:
            self.rho = None; self.r0 = self.cnt / N
    def dense(self):
        x = -(self.rho if self.thin else np.full(self.N, self.r0))
        x[self.pos] += 1.0
        return x
    def X(self, th):
        s = np.exp(-2j*np.pi*th*self.pos).sum()
        if not self.thin:
            # sum_{n<N} e^{-2 pi i th n} closed form
            z = np.exp(-2j*np.pi*th)
            g = (1 - z**self.N) / (1 - z) if abs(1 - z) > 1e-14 else self.N
            return s - self.r0 * g
        return s - dense_eval(self.rho, th)
    def S(self, th): return abs(self.X(th))**2 / self.cnt
def spectrum(seq, bands):
    N = seq.N; M = 4 * N
    x = seq.dense()
    F = np.fft.rfft(x, M); P = (F.real**2 + F.imag**2) / seq.cnt
    del F
    res = []
    for lo, hi in bands:
        i0 = int(math.ceil(lo * M)); i1 = int(hi * M)
        i = i0 + int(np.argmax(P[i0:i1+1]))
        th0 = i / M
        r = minimize_scalar(lambda t: -seq.S(t), bounds=(max(lo, th0 - 1/M), min(hi, th0 + 1/M)), method='bounded', options={'xatol': 1e-12 / 1})
        th = r.x; S = -r.fun
        if seq.S(th0) > S: th, S = th0, seq.S(th0)
        res.append((th, S))
    return res
def controls(seq, bands, rng, nc=5):
    out = [[] for _ in bands]
    pr = seq.rho if seq.thin else np.full(seq.N, seq.r0)
    for c in range(nc):
        u = rng.random(seq.N) < pr
        idx = np.flatnonzero(u)
        if len(idx) > seq.cnt: idx = np.sort(rng.choice(idx, seq.cnt, replace=False))
        elif len(idx) < seq.cnt:
            free = np.setdiff1d(np.arange(seq.N), idx, assume_unique=True)
            idx = np.sort(np.concatenate([idx, rng.choice(free, seq.cnt - len(idx), replace=False)]))
        s2 = Seq(idx, seq.N, seq.thin)
        if seq.thin: s2.rho = seq.rho; 
        sp = spectrum(s2, bands)
        for b in range(len(bands)): out[b].append(sp[b][1])
    return out
def match(th, k):
    res = []
    # m / (k+1) within 1/L, m >= 1 (m = 0 only noted)
    if k > 0:
        m = round(th * (k + 1))
        if abs(th - m / (k + 1)) <= 1 / L:
            res.append('m=%d/%d' % (m, k + 1) if m >= 1 else 'm=0(theta<1/L)')
    for j in range(1, 6):
        if abs(th - j * TH0) <= 0.1 * j * TH0: res.append('line%dx' % j)
    return res
def bhat(Bl, th):
    z = np.exp(-2j*np.pi*th*Bl).sum() / len(Bl)
    return z.real, abs(z)
def most_neg(Bl):
    ths = np.arange(0.01, 0.5 + 1e-9, 1e-5)
    vals = np.empty(len(ths))
    for a in range(0, len(ths), 5000):
        vals[a:a+5000] = np.cos(2*np.pi*np.outer(ths[a:a+5000], Bl)).sum(axis=1) / len(Bl)
    i = int(np.argmin(vals))
    r = minimize_scalar(lambda t: np.cos(2*np.pi*t*Bl).sum() / len(Bl), bounds=(ths[max(i-1, 0)], ths[min(i+1, len(ths)-1)]), method='bounded', options={'xatol': 1e-12})
    return (r.x, r.fun) if r.fun < vals[i] else (ths[i], vals[i])
def run(job):
    name, p, b, k, fate = job
    h, oc = a3info(name)
    top = max(oc) + 1
    E = min(top, 24)
    pre, mine, gate, h = gen(name, E)
    mem = np.fromfile(pre + '.members', dtype=np.uint32).astype(np.int64)
    B = np.fromfile(pre + '.basis', dtype=np.uint32).astype(np.float64)
    R = np.fromfile(pre + '.raw', dtype=np.uint32).astype(np.float64)
    n0 = 2**(E-1); N = n0
    pos = mem[(mem > n0) & (mem <= 2*n0)] - n0 - 1
    thin = fate == 'THIN'
    seq = Seq(pos, N, thin)
    bands = [(1e-3, 0.5), (1e-5, 1e-3), (2**-18, 1e-3)]
    sp = spectrum(seq, bands)
    rng = np.random.default_rng(12345 + __import__("zlib").crc32(name.encode()) % 1000)
    ctl = controls(seq, bands, rng)
    mn = most_neg(B)
    rec = dict(name=name, p=p, b=b, k=k, fate=fate, E=E, A3top=top, gate=gate, cnt=seq.cnt, nB=len(B), nRaw=len(R), dupuncut=(len(B) == len(R) and k > 0), mneg=mn)
    for tag, (th, S), cs in zip(['hi', 'lo', 'lo18'], sp, ctl):
        rec[tag] = dict(th=th, S=S, ctl_mean=float(np.mean(cs)), ctl_max=float(np.max(cs)), match=match(th, k),
                        cut=bhat(B, th), unc=bhat(R, th))
    return rec
if __name__ == '__main__':
    jobs = [l.split() for l in open(sys.argv[1]) if l.strip()]
    done = set()
    if os.path.exists(sys.argv[2]): done = {json.loads(l)['name'] for l in open(sys.argv[2])}
    for j in jobs:
        if j[0] in done: continue
        job = (j[0], j[1], j[2], int(j[3]), j[4])
        r = run(job)
        with open(sys.argv[2], 'a') as f: f.write(json.dumps(r) + '\n')
        print(j[0], 'E', r['E'], 'gate', r['gate'], 'hi', r['hi']['th'], round(r['hi']['S'],1), 'lo', r['lo']['th'], round(r['lo']['S'],1), flush=True)
