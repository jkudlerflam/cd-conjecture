"""Search over ALL closure-respecting gates Gamma >= T(A) (caveat 1 of codes/README): Gamma(w) = g[nf(w)] and
fields(w) in A^2, with g[x]=1 forced on non-field contents of T(A). SAT over g with exact clauses for
EXCL/FIELD/(SPACING) and CONS (PROOF.md sec. 1). Own code (uses mychk.gate_set for T(A) only)."""
import sys, itertools
import numpy as np
sys.path.insert(0, '/tmp/audit/pylib'); sys.path.insert(0, '/tmp/audit/sweep2/c')
from pysat.solvers import Cadical153
from mychk import gate_set

def gext(l, D, cst, A, s, e, spacing, return_model=False):
    r = e - s; m = len(D); F1 = [p - s for p in D]; F2 = [p + l - s for p in D]
    fk = F1 + F2; NF = [k for k in range(r) if k not in fk]; nnf = len(NF)
    W = np.arange(1 << r, dtype=np.int64)
    bit = lambda w, k: (w >> (r - 1 - k)) & 1
    nf = np.zeros(1 << r, np.int64)
    for k in NF: nf = 2 * nf + bit(W, k)
    f1 = np.zeros(1 << r, np.int64); f2 = np.zeros(1 << r, np.int64)
    for k in F1: f1 = 2 * f1 + bit(W, k)
    for k in F2: f2 = 2 * f2 + bit(W, k)
    inA = np.zeros(1 << m, bool); inA[list(A)] = True
    fok = inA[f1] & inA[f2]
    T = gate_set(l, list(D), cst, A, s, e)
    G0 = sorted({int(nf[w]) for w in T})
    # sanity: T == G0 x A^2
    assert len(T) == len(G0) * len(A) ** 2
    # candidate windows (fields in A) built from (x, a, b)
    xs = np.arange(1 << nnf); comp = np.zeros((1 << nnf, len(A), len(A)), np.int64)
    for xi in range(1 << nnf):
        for ia, a in enumerate(A):
            for ib, b in enumerate(A):
                w = 0
                for t, k in enumerate(NF): w |= ((xi >> (nnf - 1 - t)) & 1) << (r - 1 - k)
                for j, k in enumerate(F1): w |= ((a >> (m - 1 - j)) & 1) << (r - 1 - k)
                for j, k in enumerate(F2): w |= ((b >> (m - 1 - j)) & 1) << (r - 1 - k)
                comp[xi, ia, ib] = w
    full = (1 << r) - 1; V = lambda x: int(x) + 1
    cls = set()
    for x in G0: cls.add((V(x),))
    for dl in [x for x in range(-(r - 1), r) if x]:
        nfb = abs(dl); o = np.arange(1 << nfb, dtype=np.int64)
        forb = dl > 0 and (dl < l or any(set(F) & set(k + dl for k in G) and set(F) != set(k + dl for k in G)
                                         for F in (F1, F2) for G in (F1, F2)) or (spacing and l < dl < 2 * l))
        for xi in range(1 << nnf):
            w0 = comp[xi].reshape(-1)                       # variants
            if dl > 0: wd = ((w0[:, None] << nfb) & full) | o[None, :]
            else: wd = (w0[:, None] >> nfb) | (o[None, :] << (r - nfb))
            ok = fok[wd]; y = nf[wd]                       # shape (variants, o)
            if forb:
                for yy in np.unique(y[ok]): cls.add(tuple(sorted((-V(xi), -V(yy)))))
            # CONS per column o
            anyok = ok.any(0); allok = ok.all(0)
            for oi in np.nonzero(anyok)[0]:
                ys = np.unique(y[ok[:, oi], oi])
                if not allok[oi]:
                    for yy in ys: cls.add(tuple(sorted((-V(xi), -V(yy)))))
                elif len(ys) > 1:
                    for y1, y2 in zip(ys, np.r_[ys[1:], ys[:1]]):
                        cls.add((-V(xi), -V(y1), V(y2)))
    S = Cadical153()
    for c in cls: S.add_clause(list(c))
    sat = S.solve()
    if sat and return_model:
        mod = S.get_model(); return True, [x for x in range(1 << nnf) if mod[x] > 0], G0
    return sat, None, G0
