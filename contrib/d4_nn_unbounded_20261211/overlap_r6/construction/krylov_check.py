"""krylov_check.py — exact checks of the literal r6_ov_* bonds (open chains, full Hilbert space, no truncation).
(1) Krylov components of the literal bond's move graph (nonzero off-diagonal entries) vs the claimed invariants.
(2) reaches(): exact test that the bond algebra (all products of the literal h_j) carries basis state a to b,
    i.e. no hidden (non-classical) conserved quantity separates two configurations of one Krylov component.
Claude Opus 5.5 for Sal Pace, 2026-12-11."""
import sys, os, itertools
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'candidates'))
import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

def bond_ops(h, L):
    ops = []
    for j in range(L - 1):
        ops.append(sp.kron(sp.kron(sp.identity(4 ** j), sp.csr_matrix(h)), sp.identity(4 ** (L - 2 - j))).tocsr())
    return ops

def components(h, L):
    A = sum(abs(o) for o in bond_ops(h, L))
    A = A - sp.diags(A.diagonal())
    return connected_components(A, directed=False)

def reaches(h, L, sa, sb, tol=1e-8):
    """Is basis state |b> in the cyclic subspace of |a> under the bond algebra (all products of the h_j)?
    Exact test that the literal dynamics (any couplings, any time) connects a to b with nonzero amplitude
    for some element of the algebra.  Returns the norm of the projection of |b> onto that subspace."""
    ops = bond_ops(h, L)
    N = 4 ** L
    Q = np.zeros((N, 0))
    v = np.zeros(N); v[sa] = 1.0
    Q = v[:, None]; frontier = [v]
    while frontier:
        new = []
        for f in frontier:
            for o in ops:
                w = o @ f
                w = w - Q @ (Q.T @ w); w = w - Q @ (Q.T @ w)
                nw = np.linalg.norm(w)
                if nw > tol:
                    w /= nw; Q = np.hstack([Q, w[:, None]]); new.append(w)
        frontier = new
    return np.linalg.norm(Q[sb, :]), Q.shape[1]


def word(x, L): return [(x // 4 ** (L - 1 - i)) % 4 for i in range(L)]

def check_wallcarrier():
    from r6_ov_wallcarrier import bond
    rng = np.random.default_rng(1)
    for tw in (0.0, 0.7):
        h = bond(t=1, tw=tw, U=0.8, V=0.3)
        for L in (5, 6, 7):
            n, lab = components(h, L)
            # claimed invariant
            inv = {}
            for x in range(4 ** L):
                w = word(x, L)
                if tw == 0: key = tuple(a for a in w if a != 3)
                else: key = (tuple(a for a in w if a in (0, 1)), w.count(2))
                inv.setdefault(key, set()).add(lab[x])
            exact = all(len(s) == 1 for s in inv.values()) and len(inv) == n
            print(f'wallcarrier tw={tw} L={L}: Krylov components {n}, equal to the claimed invariant classes: {exact}')
    enc = lambda s, L: int(s, 4)
    h = bond(t=1, tw=0.7, U=0.8, V=0.3)
    nb, dim = reaches(h, 7, enc('2012123', 7), enc('2022113', 7))
    print(f"wallcarrier tw=0.7 L=7: |2 01 2 1 2 3> reaches |2 0 2 11 2 3> (segment words (01,1)->(0,11)): "
          f"projection norm {nb:.3f}, cyclic dim {dim}")
    h = bond(t=1, tw=0.0, U=0.8, V=0.3)
    nb, dim = reaches(h, 7, enc('2012123', 7), enc('2122013', 7))
    print(f"wallcarrier tw=0   L=7: |2 01 2 1 2 3> reaches |2 1 2 01 2 3> (segments pass): projection norm {nb:.3f}, "
          f"cyclic dim {dim}")

def check_fusion():
    from r6_ov_fusion import bond
    rng = np.random.default_rng(2)
    h = bond()
    for L in (6, 7, 8):
        n, lab = components(h, L)
        print(f'fusion L={L}: Krylov components {n}')
    # literal-bond components vs monoid search classes
    from monoid_search import classes
    rep = np.arange(16)
    for cl in ([1, 4, 11, 14], [6, 9], [7, 13]):
        for p in cl: rep[p] = min(cl)
    L = 8
    n, lab = components(h, L); R = classes(rep, L)
    same = len(set(zip(lab, R))) == n == len(set(R))
    print('fusion: literal-bond components == monoid classes at L=8:', same)
    L = 10
    R = classes(rep, L)
    enc = lambda s: int(s + '0' * (L - len(s)), 4)
    a, b = enc('120120133'), enc('130130122')
    print("fusion L=10: [12 0 12 0 133 0] == [13 0 13 0 122 0] (content transfer among 3 objects):", R[a] == R[b])
    nb, dim = reaches(h, L, a, b)
    print(f"fusion L=10: literal bond algebra connects them: projection norm {nb:.3f}, cyclic dim {dim}")
    a, b = enc('12013'), enc('13012')
    print("fusion L=10: [12 0 13] == [13 0 12] (passing):", R[a] == R[b])

if __name__ == '__main__':
    check_wallcarrier(); check_fusion()
