# the roster: the contrast (Wunderlich's starts, U(1,2)'s positions below 100), the arm, U(1,3), U(2,3), the bridge's M = 99 twin
import json, sys
FA, FB = 0.3833113227155613, -0.0024418083706051743     # (f) solved in table1.py (convention A, line continuation)
R = []
def add(tag, N, start, form='printed', line='U12', M=100, L=None): R.append(dict(tag=tag, N=N, M=M, start=start, form=form, line=line, L=L))
for N in (1 << 15, 1 << 20, 1 << 22):
    for form in ('printed', 'diag'):
        add('c_0.26', N, ['const', 0.26], form); add('f_linear', N, ['lin', FA, FB], form); add('U12_pos', N, ['ulam', 1, 2], form)
        add('e_inv', N, ['inv'], form); add('a_sqrt', N, ['sqrt'], form); add('d_0.2187', N, ['const', 0.2187], form); add('b_log_p1=0', N, ['log', 0.0], form)
for N in (1 << 20, 1 << 22):
    for form in ('printed', 'diag'):
        add('U13_pos', N, ['ulam', 1, 3], form, 'U13'); add('U23_pos', N, ['ulam', 2, 3], form, 'U23')
    add('U12_pos_M99', N, ['ulam', 1, 2], 'printed', 'U12', M=99)
for N in (1 << 20, 1 << 22):
    for sd in range(1, 61): add(f'rand26_s{sd}', N, ['rand', 26, sd])
json.dump(R, open(sys.argv[1], 'w'), indent=0); print(len(R), 'jobs')
