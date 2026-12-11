"""Theorem-1 family (sync-bit words, general_gate of qubit_range3_20261210/compiler/gated.py): smallest range r
at which the gate satisfies CONS alone (EXCL and FIELD dropped).  usage: cons_only.py m d rmax lmax"""
import sys, itertools, time
sys.path.insert(0, 'contrib/qubit_range3_20261210/compiler')
from gated import general_gate

def cons_ok(g):
    for delta in sorted([x for x in range(-(g.r-1), g.r) if x], key=abs):
        bits, iab, io, nab, no = g.configs(delta)
        gg = g.gamma(bits, delta).reshape(nab, no)
        if not (gg.all(0) | (~gg).all(0)).all(): return False
    return True

m, d, rmax, lmax = map(int, sys.argv[1:5]); t0 = time.time()
As = list(itertools.combinations(range(2**m), d))
for r in range(2*m+1, rmax+1):
    hits = 0; ex = None
    for l in range(m+1, lmax+1):
        for rest in itertools.combinations(range(1, l), m-1):
            D = [0] + list(rest); spread = D[-1] + 1
            if l + spread > r: continue
            for start in range(-(l-1), 1):
                if start + r < l + spread: continue
                for u in itertools.product((0, 1), repeat=l-m):
                    for A in As:
                        g = general_gate(l, D, u, start, start + r, list(A))
                        if cons_ok(g):
                            hits += 1; ex = ex or (l, D, u, start, A)
    print('r', r, 'CONS-only hits', hits, ex, round(time.time()-t0, 1), flush=True)
    if hits: break
