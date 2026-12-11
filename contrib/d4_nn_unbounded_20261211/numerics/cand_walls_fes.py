"""iDMRG finite-entanglement scaling for candidates/walls_ab_pair_d4.py at fixed (N_c, N_f) per unit cell.
python cand_walls_fes.py n [chis]   -> data/cand/walls_n{n}_fes.json
Cell = n+3 sites holding one wall (A B) when n is odd, else 2(n+3) with two walls; N_f = (data sites)/2."""
import os, sys, json, time, importlib.util
os.environ.setdefault('OMP_NUM_THREADS', '1')
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'tools'))
import numpy as np
from dmrg import idmrg_scan, fit_fes
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('c', os.path.join(HERE, '../candidates/walls_ab_pair_d4.py'))
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
n = int(sys.argv[1]); chis = [int(x) for x in (sys.argv[2] if len(sys.argv) > 2 else '16,32,48,64,96').split(',')]
reps = 1 if n % 2 == 1 else 2
cell = []
for r in range(reps):
    data = n + 1                      # cell of n+3 sites: wall (2) + n+1 data letters
    nf = data // 2 if reps == 1 else (data // 2 + (r % 2) * (data % 2))  # B counts as filled: N_f = #1 + #B
    # place A B then data: B contributes 1 to N_f
    ones = (data - 1) // 2 if reps == 1 else nf - 1
    ones = max(0, ones)
    cell += [2, 3] + [1] * ones + [0] * (data - ones)
qloc = [[0, 0], [0, 1], [1, 0], [1, 1]]
print('cell', cell, 'Nc', sum(1 for x in cell if x >= 2), 'Nf', sum(1 for x in cell if x in (1, 3)), flush=True)
t = time.time()
rows, psi = idmrg_scan(m.bond(), 4, chis, cell=len(cell), verbose=True, qloc=qloc, init=cell)
c, slopes = fit_fes(rows)
print('c_fit', c, 'slopes', np.round(slopes, 3), time.time() - t)
json.dump(dict(n=n, cell=cell, rows=rows, c_fit=c, slopes=slopes), open(os.path.join(HERE, f'data/cand/walls_n{n}_fes.json'), 'w'))
