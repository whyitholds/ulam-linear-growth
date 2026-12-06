# extra: share at P=170 and top few P, same data and same code path as period.py (read-only helper, not the package's reader)
import numpy as np
M = np.fromfile('dump/w_L8000_p0.4_b4.u32', dtype=np.uint32).astype(np.int64); top = int(M[-1])
j = max(jj for jj in range(13, 30) if (1 << (jj + 1)) <= top + (1 << jj) // 1000 + 1)
x = M[(M > (1 << j)) & (M <= (2 << j))]; Ms = np.zeros(int(M[-1]) + (1 << 23), dtype=bool); Ms[M] = True
xs = x[x + (1 << 22) <= Ms.size - 1]
sm = np.array([Ms[xs + P].mean() for P in range(1, 4097)])
print('j', j, 'K', len(x), 'len xs', len(xs), 'share P=170 %.4f' % sm[169], 'P=89 %.4f' % sm[88])
o = np.argsort(-sm)[:5]; print('top5', ' '.join('%d:%.4f' % (i+1, sm[i]) for i in o))
print('top5 exactly, of the %d members read:' % len(xs), ' '.join('%d:%d (%.6f)' % (i+1, int(Ms[xs + i + 1].sum()), sm[i]) for i in o))
