"""Positive control for scan_pad/scan_proj criteria: the n = 2, R = 6 Hubbard-type move graph of CONSTRUCTION.md §3a
(A = '1', B = '11', D = '111'), written as width-6 patterns (shorter terms extended by all right contexts), run through
the same mobile/passing/protected tests (objects separated by >= R-1 = 5 zeros, merged states allowed).
Expected: W = {'1', '11'}.  Usage: python3 scan_control.py
"""
import itertools, re, numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
R, G = 6, 5
base = [('0100', '0010'), ('01100', '00110'), ('010110', '001110'), ('011010', '001110')]
moves = set()
for a, b in base:
    for ctx in itertools.product('01', repeat=R - len(a)):
        c = ''.join(ctx); moves.add((int(a + c, 2), int(b + c, 2)))
words = [w for l in range(1, 6) for w in (''.join(x) for x in itertools.product('01', repeat=l))
         if w[0] == '1' and w[-1] == '1' and '0' * G not in w]
def parse(s):
    return tuple(sorted(o for o in re.split('0{%d,}' % G, s.strip('0')) if o)) if '1' in s else ()
cache = {}
def comps(L, N):
    if (L, N) in cache: return cache[(L, N)]
    st = np.array(sorted(sum(1 << (L - 1 - i) for i in c) for c in itertools.combinations(range(L), N)), dtype=np.int64)
    rows, cols = [], []
    for p, q in moves:
        for pos in range(L - R + 1):
            sh = L - R - pos; win = (st >> sh) & (2 ** R - 1)
            for a, b in ((p, q), (q, p)):
                sel = np.nonzero(win == a)[0]
                if len(sel): rows.append(sel); cols.append(np.searchsorted(st, st[sel] ^ ((a ^ b) << sh)))
    r = np.concatenate(rows); c = np.concatenate(cols)
    _, lab = connected_components(coo_matrix((np.ones(len(r)), (r, c)), shape=(len(st),) * 2), directed=False)
    cache[(L, N)] = (st, lab); return st, lab
def cid(s):
    st, lab = comps(len(s), s.count('1')); return lab[np.searchsorted(st, int(s, 2))]
def prot(s, content):
    st, lab = comps(len(s), s.count('1')); i = cid(s)
    for x in st[lab == i]:
        p = parse(format(int(x), f'0{len(s)}b'))
        # objects separated by >= G zeros; a run '0'*G inside an object never happens for these runs
        if len(p) >= 2 and p != content: return False
    return True
z = '0' * G
mob = [u for u in words if len(u) <= 3 and cid(z + u + z + '0') == cid(z + '0' + u + z)]
print('mobile words:', mob)
for u, v in itertools.combinations_with_replacement(mob, 2):
    s = z + u + z + v + z; t = z + v + z + u + z
    print(f'  ({u},{v}): passing {cid(s) == cid(t)}, protected {prot(s, tuple(sorted((u, v))))}')
