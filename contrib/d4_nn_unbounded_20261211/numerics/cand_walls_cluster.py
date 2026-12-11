"""Do the walls of candidates/walls_ab_pair_d4.py stay apart at finite wall density?
Ring ED in the fixed (N_c, N_f) sector, all momenta; weight of the ground state on configurations whose carriers
(A, B) form r contiguous runs.  Output: data/cand/walls_cluster.txt.  ~1 min."""
import os, sys, importlib.util
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'tools'))
import numpy as np
from ed import SectorQ
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('c', os.path.join(HERE, '../candidates/walls_ab_pair_d4.py'))
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
q = np.array([[0, 0], [0, 1], [1, 0], [1, 1]])
out = []
for kw in [dict(), dict(V=2.0), dict(w=0.1, g=0.1)]:
    h = m.bond(**kw)
    for L, Q in [(8, [4, 2]), (10, [4, 3])]:
        c = {}; best = None
        for n in range(L):
            s = SectorQ(h, 4, L, n, q, Q, reps_cache=c); w, V = s.lowest(1, vecs=True)
            if best is None or w[0] < best[0]:
                best = (w[0], n, s, V[:, 0])
        E, n, s, v = best
        S, A = s.to_full_states(v)
        p = np.abs(A) ** 2
        runs = []
        for st in S:
            car = [((st // 4 ** j) % 4) >= 2 for j in range(L)]
            runs.append(sum(1 for j in range(L) if car[j] and not car[j - 1]))
        runs = np.array(runs)
        line = f'{kw} L={L} (N_c,N_f)={Q} E0/L={E/L:.5f} k=2pi*{n}/L  P(1 carrier run)={p[runs==1].sum():.3f}  P(2 runs)={p[runs==2].sum():.3f}'
        print(line, flush=True); out.append(line)
open(os.path.join(HERE, 'data/cand/walls_cluster.txt'), 'w').write('\n'.join(out) + '\n')
