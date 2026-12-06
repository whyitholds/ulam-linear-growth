# usage: build_tables.py L...  -> prints per-set table and per-a counts (six sets a cell) from work/read_L{L}.json
import sys, json, collections
def takes(th,st,ctl,t0): return abs(th-t0)<=3.5e-5 and st>3*ctl
for L in map(int,sys.argv[1:]):
    R=json.load(open(f'work/read_L{L}.json'))
    print(f'\n### L = {L}: per set (window (2^{R[0]["ce"]-1}, 2^{R[0]["ce"]}]) \n')
    print('| set | stored dose-table row (class, line, strength, locked<=1e-5) | sequence, same reader (class, theta, strength) | takes theta0 | recursion (class, level d2, theta, strength) | takes theta0 |')
    print('|---|---|---|---|---|---|')
    agg=collections.defaultdict(lambda: collections.Counter())
    for r in R:
        sk=takes(r['seq_th'],r['seq_str'],r['seq_ctl'],r['t0']); rk=takes(r['rec_th'],r['rec_str'],r['rec_ctl'],r['t0'])
        print(f"| {r['tag'].split('_',1)[1]} | {r['stored_cls']}, {r['stored_th']:.6f}, {r['stored_str']:.3f}, {'LOCK' if r['stored_locked'] else 'no'} | {r['seq_cls']}, {r['seq_th']:.6f}, {r['seq_str']:.3f} | {'TAKES' if sk else 'no'} | {r['rec_cls']}, {r['rec_d2']:.2e}, {r['rec_th']:.6f}, {r['rec_str']:.3f} | {'TAKES' if rk else 'no'} |")
        c=agg[r['a']]; c['n']+=1; c['seq_flat']+=r['seq_cls']=='FLAT'; c['stored_lock']+=r['stored_locked']; c['seq_takes']+=sk
        c['rec_flat']+=r['rec_cls']=='FLAT'; c['rec_curve']+=r['rec_cls']=='CURVE'; c['rec_takes']+=rk; c['both_flat']+=(r['seq_cls']=='FLAT' and r['rec_cls']=='FLAT'); c['same_fate']+=r['seq_cls']==r['rec_cls']
        c['seq_flat_rec_curve']+=(r['seq_cls']=='FLAT' and r['rec_cls']=='CURVE')
    print(f'\n### L = {L}: counts by a (sets per cell, both theta0)\n')
    print('| a | sets | sequence levels (FLAT) | sequence takes theta0 (3.5e-5, 3x ctl) | stored table: locked (1e-5) | recursion levels (FLAT) | recursion follows curve | recursion takes theta0 | same fate | sequence FLAT but recursion CURVE |')
    print('|---|---|---|---|---|---|---|---|---|---|')
    for a in sorted(agg):
        c=agg[a]; print(f"| {a} | {c['n']} | {c['seq_flat']} | {c['seq_takes']} | {c['stored_lock']} | {c['rec_flat']} | {c['rec_curve']} | {c['rec_takes']} | {c['same_fate']} | {c['seq_flat_rec_curve']} |")
