# g_values.py -- added to the package on 6 December 2026; not one of the programs of the reply. It prints the kernel g of the
# proof page at the given n, as canon_measure.py defines it (its configure(), the splice at 16, order 2 as in the page's
# command), as outward decimal bounds: the true value lies between the two printed numbers.
# usage (from the folder of the supplement): python3 -B g_values.py N [N ...]   (-B: no bytecode cache is written into programs/)
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'programs'))
from flint import ctx
from canon_measure import configure, outdecimal
ctx.prec = 256
g = configure(16, 2)
for a in sys.argv[1:]:
    n = int(a); v = g(n)
    print('g(%d) between %s and %s' % (n, outdecimal(v, False, 10), outdecimal(v, True, 10)))
