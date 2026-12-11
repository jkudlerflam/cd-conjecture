"""Bidirectional BFS: are two length-L words in one Krylov component of a class structure (generic amplitudes)?
usage: python bibfs.py 'cl1;cl2;..' w1 w2 [pbc] [cap]"""
import sys, numpy as np
sys.path.insert(0, '.')
from adv6 import apply_offdiag
cls = [c.split(',') for c in sys.argv[1].split(';')]; w1, w2 = sys.argv[2], sys.argv[3]
pbc = len(sys.argv) > 4 and sys.argv[4] == 'pbc'; cap = int(sys.argv[5]) if len(sys.argv) > 5 else 8_000_000
h = np.zeros((16, 16))
for cl in cls:
    for a in cl:
        for b in cl:
            if a != b: h[int(a, 4), int(b, 4)] = -1.0
L = len(w1); assert len(w2) == L
A = {int(w1, 4)}; B = {int(w2, 4)}; fa = np.array(list(A)); fb = np.array(list(B))
res = None
while len(fa) and len(fb):
    if len(A) > len(B): A, B, fa, fb = B, A, fb, fa
    _, dst, _ = apply_offdiag(fa, h, 4, L, pbc)
    new = set(np.unique(dst).tolist())
    if new & B: res = True; break
    new -= A; A |= new; fa = np.array(sorted(new), dtype=np.int64)
    if len(A) + len(B) > cap: res = None; break
else:
    res = False
print(w1, w2, 'pbc' if pbc else 'obc', '->', {True: 'SAME component', False: 'DIFFERENT components (exhausted)', None: 'cap reached'}[res], len(A) + len(B), flush=True)
