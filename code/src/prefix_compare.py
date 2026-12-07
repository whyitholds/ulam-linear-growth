# prefix_compare.py NEW.jsonl STORED.jsonl: each run of NEW is compared with the run of the same name in STORED, at every height NEW holds
# (fate, line, the density and ratio within 1e-6 relative, theta to 1e-9, strength and control to 1e-6 relative). Prints PASS / FAIL per run;
# exit 1 on any FAIL. (A run read at 2^22 only is compared with the 2^22 reading of the stored run.)
import sys, json
new = [json.loads(l) for l in open(sys.argv[1])]; old = {r['name']: r for r in map(json.loads, open(sys.argv[2]))}
def close(a, b, rel): return abs(a - b) <= rel * max(abs(a), abs(b), 1e-12)
bad = 0
for r in new:
    s = old.get(r['name']); errs = []
    if s is None: errs.append('not in the stored file')
    else:
        if r['basis'] != s['basis']: errs.append('basis')
        for H in [k for k in r if k.startswith('H')]:
            a, b = r[H], s.get(H)
            if b is None: errs.append(H + ' not stored'); continue
            if a['cls'] != b['cls'] or a['line'] != b['line']: errs.append(f"{H} fate/line {a['cls']},{a['line']} vs {b['cls']},{b['line']}")
            for k in ('density', 'ratio', 'ratio_prev', 'strength', 'ctl', 'sum_window'):
                if not close(a[k], b[k], 1e-6): errs.append(f'{H} {k} {a[k]} vs {b[k]}')
            if abs(a['theta'] - b['theta']) > 1e-9: errs.append(f"{H} theta {a['theta']} vs {b['theta']}")
            if (a['dist'] is None) != (b['dist'] is None) or (a['dist'] is not None and abs(a['dist'] - b['dist']) > 1e-9): errs.append(f'{H} dist')
    print(('PASS  ' if not errs else 'FAIL  ') + r['name'] + ' (' + ', '.join(k for k in r if k.startswith('H')) + ') ' + ('equals its stored reading' if not errs else '; '.join(errs))); bad += bool(errs)
sys.exit(1 if bad else 0)
