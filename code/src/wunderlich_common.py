# shared helpers: run wunderlich_wrec ($ULAM_BIN/wunderlich_wrec, compiled by the run scripts), parse its output
import subprocess, os
HERE = os.path.dirname(os.path.abspath(__file__))
WREC = os.path.join(os.environ.get('ULAM_BIN', HERE), 'wunderlich_wrec')

def run(N, M, kind, *args, flags=(), dump=None):
    cmd = ['nice', '-n', '10', WREC, str(N), str(M), kind] + [str(a) for a in args] + list(flags)
    if dump: cmd += ['-d', dump]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    return parse(out), out

def parse(out):
    d = {'oct': {}, 'pn': {}}
    for l in out.splitlines():
        t = l.split()
        if not t: continue
        if t[0] == 'oct': d['oct'][int(t[1])] = float(t[2])
        elif t[0] == 'pn': d['pn'][int(t[1])] = (float(t[2]), float(t[4]))
        elif t[0] == 'at5000': d['p5000'], d['s5000'], d['S'] = float(t[2]), float(t[4]), float(t[6])
        elif t[0] == 'wrec': d['head'] = l
    return d
