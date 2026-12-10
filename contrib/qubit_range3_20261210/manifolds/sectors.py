"""Krylov-sector counts of lowest-order effective dynamics on the exponentially
degenerate faces (one representative per spin-flip pair).
Order-1 move classes (P V P with V a range-3 off-diagonal term; only ground->ground
matrix elements survive):
  gen : any ground->ground change supported in 3 consecutive sites
  X   : single-spin flips (transverse field)
  U1  : changes in 3 consecutive sites conserving the number of ones in the window
Order-2 classes (generic second-order processes; supports must interact through H0,
i.e. two 3-windows with at most one unchanged site between them):
  gen2: change supported in [a,a+2] u [b,b+2], b-a<=4  (span <= 7)
  X2  : one or two flips at sites at distance <= 2
  U1_2: as gen2 but each window conserves its number of ones
Counts states, sectors, and the largest sector, on rings L.
NOTE: the order-2 classes here (gen2, X2, U1_2) are a crude first pass and U1_2 is wrong
(it misses processes whose net change is not split window by window); use orders.py,
which composes linked operator sequences.  This file is kept for REPS/ground().
"""
import itertools, json, sys
import numpy as np
from faces import adj, CYC

REPS = {'radius2_blockade {0,001}': ('0', '001'),
        '{0,0011}': ('0', '0011'),
        '{01,001}': ('01', '001'),
        '{001,0011}': ('001', '0011'),
        'ANNNI multiphase {0,1,0011}': ('0', '1', '0011'),
        'NN blockade {0,01,001}': ('0', '01', '001'),
        '{0,001,0011}': ('0', '001', '0011'),
        '{0,011,0011}': ('0', '011', '0011'),
        '{0,1,001,0011}': ('0', '1', '001', '0011'),
        'quad {01,001,011,0011}': ('01', '001', '011', '0011'),
        'no-111 facet {0,01,001,011,0011}': ('0', '01', '001', '011', '0011')}

def ground(S, L):
    A, E = adj(S); E = set(E)
    out = []
    for n in range(2**L):
        s = format(n, '0%db' % L)
        if all((s+s[:2])[i:i+3] in E for i in range(L)):
            out.append(n)
    return out

def moves(L, cls):
    """list of (mask, constraint) : mask = changed-support bitmask allowed;
    we generate target states by xor with all nonzero submasks of support."""
    sup = []
    if cls in ('gen', 'U1'):
        for a in range(L):
            sup.append([(a+k) % L for k in range(3)])
    elif cls == 'X':
        for a in range(L):
            sup.append([a])
    elif cls in ('gen2', 'U1_2'):
        for a in range(L):
            for d in range(0, 5):
                sup.append(sorted(set([(a+k) % L for k in range(3)] + [(a+d+k) % L for k in range(3)])))
    elif cls == 'X2':
        for a in range(L):
            for d in range(0, 3):
                sup.append(sorted(set([a, (a+d) % L])))
    return sup

def bit(n, i, L):
    return (n >> (L-1-i)) & 1

def sectors(S, L, cls):
    G = ground(S, L); idx = {g: k for k, g in enumerate(G)}
    par = list(range(len(G)))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    sups = moves(L, cls)
    for g in G:
        for sp in sups:
            m = [1 << (L-1-i) for i in sp]
            for r in range(1, len(m)+1):
                for comb in itertools.combinations(m, r):
                    x = 0
                    for c in comb: x |= c
                    h = g ^ x
                    if h in idx:
                        if cls.startswith('U1'):
                            # each 3-window conserves N1: check per window (approx: whole change conserves N1 and,
                            # for U1_2, split into the two windows)
                            if bin(g & x).count('1') != bin(h & x).count('1'):
                                continue
                            if cls == 'U1_2':
                                ok = False
                                a = sp[0]
                                # try all splits into two windows of 3 at offsets a and a+d
                                for d in range(5):
                                    w1 = sum(1 << (L-1-((a+k) % L)) for k in range(3)) & x
                                    w2 = (x & ~w1) & sum(1 << (L-1-((a+d+k) % L)) for k in range(3))
                                    if (w1 | w2) != x: continue
                                    if bin(g & w1).count('1') == bin(h & w1).count('1'):
                                        ok = True; break
                                if not ok: continue
                        a, b = find(idx[g]), find(idx[h])
                        if a != b: par[a] = b
    roots = [find(k) for k in range(len(G))]
    from collections import Counter
    C = Counter(roots)
    return len(G), len(C), max(C.values()) if C else 0

if __name__ == '__main__':
    Ls = [int(x) for x in sys.argv[1:]] or [8, 10, 12, 14]
    res = {}
    for name, S in REPS.items():
        res[name] = {}
        for cls in ['gen', 'X', 'U1', 'gen2', 'X2', 'U1_2']:
            row = [sectors(S, L, cls) for L in Ls]
            res[name][cls] = {str(L): r for L, r in zip(Ls, row)}
            print(name, cls, ['L%d:%d/%d/%d' % (L, *r) for L, r in zip(Ls, row)], flush=True)
    json.dump(res, open('sectors.json', 'w'), indent=1)
