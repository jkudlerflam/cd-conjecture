"""Validate gext UNSAT by brute force over all gates G >= G0 (closure gates) for d=3 r=8 pair-SAT (frame, A)."""
import sys, itertools
sys.path.insert(0, '/tmp/audit/pylib'); sys.path.insert(0, '/tmp/audit/sweep2/c')
sys.path.insert(0, '/home/user/cd-conjecture/contrib/qubit_range_shrink_20261211/codes')
from mychk import gate_set, conditions
from gext import gext
from search import frames
d, r = 3, 8
tot = agree = 0
for fr in frames(d, r):
    l = fr.l; D = list(fr.D); cst = dict(fr.const); s, e = fr.s, fr.e; m = len(D)
    F1 = [p - s for p in D]; F2 = [p + l - s for p in D]; NF = [k for k in range(r) if k not in F1 + F2]
    for A in itertools.combinations(range(2 ** m), d):
        T0 = gate_set(l, D, cst, A, s, e)
        res = conditions(l, D, r, s, T0, want=())
        if not (res['EXCL'] and res['FIELD']): continue
        nfx = lambda w: int(''.join(str((w >> (r - 1 - k)) & 1) for k in NF) or '0', 2)
        G0 = {nfx(w) for w in T0}; others = [x for x in range(2 ** len(NF)) if x not in G0]
        full = [w for w in range(2 ** r)
                if int(''.join(str((w >> (r-1-k)) & 1) for k in F1), 2) in A and int(''.join(str((w >> (r-1-k)) & 1) for k in F2), 2) in A]
        found = False
        for kk in range(len(others) + 1):
            for extra in itertools.combinations(others, kk):
                G = G0 | set(extra); T = {w for w in full if nfx(w) in G}
                rr = conditions(l, D, r, s, T, want=())
                if not (rr['EXCL'] and rr['FIELD']): continue
                if conditions(l, D, r, s, T)['CONS']: found = True; break
            if found: break
        sat = gext(l, tuple(D), cst, list(A), s, e, False)[0]
        tot += 1; agree += (sat == found)
        print(fr.l, fr.D, fr.c, s, A, 'brute', found, 'gext', sat, flush=True)
print('total', tot, 'agree', agree)
