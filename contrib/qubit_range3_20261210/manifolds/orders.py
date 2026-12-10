"""Order-n effective connectivity on a face's ground manifold (generic coefficients).
An order-n process is a sequence of n off-diagonal range-3 operators whose supports form a
linked cluster (each new support within distance <= 2 of the union of earlier ones, so a
range-3 term of H0 couples them); intermediate states are arbitrary.  We connect g -> h
for ground g != h reachable this way.  Classes: gen (any change in a 3-window), U1 (change
in a 3-window conserving the number of ones in that window), X (single-site flips).
Prints, for each L, (#ground states, #sectors, #frozen states) and the frozen states' domain
lengths.  Usage: python3 orders.py FACE CLASS N L1 L2 ...   FACE like 0,1,0011
"""
import sys, itertools
from collections import Counter
import sectors as S

def ops_at(p, L, cls):
    w = [(p + k) % L for k in range(3)] if cls != 'X' else [p]
    bits = [1 << (L - 1 - i) for i in w]
    out = []
    for r in range(1, len(bits) + 1):
        for comb in itertools.combinations(bits, r):
            out.append(sum(comb))
    wmask = sum(bits)
    return frozenset(w), wmask, out

def run(face, cls, n, L):
    G = S.ground(face, L); idx = {g: k for k, g in enumerate(G)}
    par = list(range(len(G)))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    OPS = [ops_at(p, L, cls) for p in range(L)]
    def linked(sup, U):
        for i in sup:
            for j in U:
                d = abs(i - j); d = min(d, L - d)
                if d <= 2: return True
        return False
    def dfs(g0, s, U, k):
        if k > 0 and s != g0 and s in idx:
            a, b = find(idx[g0]), find(idx[s])
            if a != b: par[a] = b
        if k == n: return
        for p in range(L):
            sup, wmask, xs = OPS[p]
            if k > 0 and not linked(sup, U): continue
            for x in xs:
                t = s ^ x
                if cls == 'U1' and bin(s & wmask).count('1') != bin(t & wmask).count('1'):
                    continue
                dfs(g0, t, U | sup, k + 1)
    for g in G:
        dfs(g, g, frozenset(), 0)
    C = Counter(find(k) for k in range(len(G)))
    frozen = [format(G[k], '0%db' % L) for k in range(len(G)) if C[find(k)] == 1]
    return len(G), len(C), frozen

if __name__ == '__main__':
    face = tuple(sys.argv[1].split(',')); cls = sys.argv[2]; n = int(sys.argv[3])
    for L in map(int, sys.argv[4:]):
        nG, nC, fr = run(face, cls, n, L)
        print('L=%d states=%d sectors=%d frozen=%d' % (L, nG, nC, len(fr)), fr[:12], flush=True)
