import sys, os, json, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from red import Sector, partitions
AM = '/home/user/cd-conjecture/contrib/qubit_midrange_labels_20261211/allmix'
sys.path.insert(1, AM); import amodel
t = 128/3; dV = {5: -2, 7: -2, 8: -8 / t}
for L, c, J in [(24, (1, 2, 1), 0.25), (30, (2, 2, 1), 0.1), (36, (1, 2, 3), 0.5), (36, (2, 2, 2), 1.0), (36, (0, 3, 3), 1.0)]:
    S = Sector(L, c); e = S.levels(J)[0][0]
    reps = amodel.enum_reps(L, 3, sum(c), c); pr = amodel.build(3, L, c, 0, reps)
    ea = amodel.lowest(amodel.assemble(pr, J=J, Js=None, dV=dV, t=t), 1)[0] / t
    es = []
    for k in range(L // 3):
        pr = amodel.build(3, L, c, k, reps)
        if pr['n']: es.append(amodel.lowest(amodel.assemble(pr, J=J, Js=None, dV=dV, t=t), 1)[0] / t)
    print(L, c, J, 'dim', S.n, pr['n'], 'mine %.10f amodel k0 %.10f diff %.1e  min_k amodel %.10f' % (e, ea, e - ea, min(es)), flush=True)
# symmetry check: all perms equal
for c in [(1, 2, 3), (3, 2, 1), (2, 3, 1), (1, 3, 2)]:
    print(c, Sector(36, c).levels(0.5)[0][0])
