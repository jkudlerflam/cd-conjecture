"""First-order (and optional second-order) Krylov sectors on every classical d=4 NN face.

Perturbation V = sum_i v_{i,i+1}, v a generic two-site operator (it contains one-site terms), optionally constrained by
a diagonal abelian conservation law: v commutes with q(s_i)+q(s_{i+1}) for an integer charge q on the 4 colours.
All diagonal U(1)^k laws are covered: a law is the set of allowed two-site replacements (a,b)->(a',b') with
q(a)+q(b)=q(a')+q(b'); there are exactly 84 such sets for q in Z^4 including the trivial one, i.e. 83 non-trivial (|q|<=3; checked to |q|<=9);
11 up to S4.  The finest law (q Sidon, e.g. (0,1,3,7)) allows only swaps (a,b)->(b,a): all colour numbers conserved.

First order: P V P connects ground configurations g,h of the face (closed walks of H) differing on a pair of adjacent
sites (or one site).  Second order (option): two such replacements on overlapping-or-adjacent pairs through an
arbitrary intermediate state (generic coefficients, so no cancellations are assumed).
Counts connected components (sectors) of the ground set on rings of length L.

Usage: python3 sectors4.py L [order]   -> writes sectors4_L{L}_o{order}.json
Runtime: L=8 order 1: ~1 min for all 1247 classes x 85 laws.
"""
import itertools, json, sys
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
import faces4 as F

D = 4

def laws():
    out = {}
    for q in itertools.product(range(-3, 4), repeat=4):
        M = np.zeros((16, 16), dtype=bool)
        for a, b, c, e in itertools.product(range(4), repeat=4):
            if q[a] + q[b] == q[c] + q[e]:
                M[a * 4 + b, c * 4 + e] = True
        key = M.tobytes()
        if key not in out:
            out[key] = (q, M)
    gen = np.ones((16, 16), dtype=bool)
    res = [('generic', None, gen)]
    for k, (q, M) in out.items():
        if M.all():
            continue
        res.append(('q=' + ','.join(map(str, q)), q, M))
    return res

def ground_states(mask, L):
    A = F.adj(mask)
    # enumerate closed walks of length L as base-4 integers
    states = []
    def rec(prefix):
        if len(prefix) == L:
            if A[prefix[-1], prefix[0]]:
                states.append(prefix[:])
            return
        for b in range(D):
            if A[prefix[-1], b]:
                prefix.append(b); rec(prefix); prefix.pop()
    for a in range(D):
        rec([a])
    return np.array(states, dtype=np.int64).reshape(-1, L)

def window_law(M, w):
    """allowed w-site window replacements for order (w-2)+1 processes: order 1 -> w=2 (M itself);
    order 2 -> w=4: compositions of two allowed pair replacements on linked pairs (overlapping, equal or adjacent)
    inside the 4-window, together with single pair replacements (lower order)."""
    if w == 2:
        return M
    n = 4 ** 4
    def pair_op(p):
        T = np.zeros((n, n), dtype=bool)
        for x in range(n):
            dg = [(x >> (2 * (3 - t))) & 3 for t in range(4)]
            ab = dg[p] * 4 + dg[p + 1]
            for cd in np.nonzero(M[ab])[0]:
                e = dg[:]; e[p], e[p + 1] = divmod(int(cd), 4)
                T[x, sum(e[t] << (2 * (3 - t)) for t in range(4))] = True
        return T
    P = [pair_op(p) for p in range(3)]
    T = P[0] | P[1] | P[2]
    for p in range(3):
        for r in range(3):
            T |= (P[p].astype(np.int32) @ P[r].astype(np.int32)) > 0
    return T

def move_graph(S, L, w):
    """all ground->ground changes confined to a window of w consecutive sites, with their window words."""
    n = len(S)
    pw = D ** np.arange(L - 1, -1, -1)
    codes = S @ pw
    lut = -np.ones(D ** L, dtype=np.int64)
    lut[codes] = np.arange(n)
    R, C, T1 = [], [], []
    for i in range(L):
        sites = [(i + t) % L for t in range(w)]
        old = np.zeros(n, dtype=np.int64)
        for t in sites:
            old = old * 4 + S[:, t]
        base = codes - sum(S[:, t] * pw[t] for t in sites)
        for x in range(4 ** w):
            dg = [(x >> (2 * (w - 1 - t))) & 3 for t in range(w)]
            new = base + sum(dg[t] * pw[sites[t]] for t in range(w))
            idx = lut[new]
            sel = (idx >= 0) & (idx != np.arange(n))
            R.append(np.nonzero(sel)[0]); C.append(idx[sel]); T1.append(old[sel] * 4 ** w + x)
    return n, np.concatenate(R), np.concatenate(C), np.concatenate(T1), w

def sectors(mg, T):
    n, R, C, T1, w = mg
    if n == 0:
        return 0, 0
    ok = T.reshape(-1)[T1]
    G = coo_matrix((np.ones(ok.sum()), (R[ok], C[ok])), shape=(n, n))
    ncomp, lab = connected_components(G, directed=False)
    sizes = np.bincount(lab)
    return int(ncomp), int((sizes == 1).sum())

def main():
    L = int(sys.argv[1]); order = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    rows = json.load(open('faces4.json'))
    w = 2 if order == 1 else 4
    LAWS = [(nm, q, window_law(M, w)) for nm, q, M in laws()]
    out = []
    for r in rows:
        if r['rho'] > float(sys.argv[3] if len(sys.argv) > 3 else 3.99):   # skip zero bond (and optionally dense faces)
            continue
        S = ground_states(r['mask'], L)
        rec = dict(mask=r['mask'], edges=r['edges'], rho=r['rho'], n=len(S), res={})
        mg = move_graph(S, L, w)
        for name, q, M in LAWS:
            rec['res'][name] = sectors(mg, M)
        out.append(rec)
    json.dump(out, open(f'sectors4_L{L}_o{order}.json', 'w'))
    print('done', len(out))

if __name__ == '__main__':
    main()
