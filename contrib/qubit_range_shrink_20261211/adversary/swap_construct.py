"""Adversary: explicit counterexample to transferring lowerbound/ Theorem A to a SPECIFIC bond.
Bond h = SWAP on C^3 (x) C^3 (SU(3) Heisenberg chain).  Code W (l=3) given on the command line.  Solve for a range-r
operator Q (all 2^r x 2^r entries, plus a shift beta) with H_L J = J (P_N(h) + beta) on a ring of N words, by least
squares, then verify the solution literally on other ring sizes.
Usage: python3 swap_construct.py r N_fit "000,001,010" [Ncheck ...]
"""
import sys, itertools, json
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl


def build(W, r, N, d):
    """Return (A, b) linear system for x = (vec Q, beta), using h = SWAP."""
    l = len(W[0]); L = l * N
    nQ = 4 ** r
    rows, cols, vals = [], [], []
    rhs = {}
    eq = {}
    def eid(key):
        if key not in eq: eq[key] = len(eq)
        return eq[key]
    for labs in itertools.product(range(d), repeat=N):
        s = ''.join(W[a] for a in labs); x = int(s, 2)
        for i in range(L):
            pos = [(i + k) % L for k in range(r)]
            y = int(''.join(s[p] for p in pos), 2)
            for y2 in range(2 ** r):
                t = list(s)
                for k, p in enumerate(pos): t[p] = str((y2 >> (r - 1 - k)) & 1)
                e = eid((x, int(''.join(t), 2)))
                rows.append(e); cols.append(y2 * 2 ** r + y); vals.append(1.0)
        # beta on diagonal
        e = eid((x, x)); rows.append(e); cols.append(nQ); vals.append(-1.0)
        # J P_N(SWAP) |labs>
        for k in range(N):
            l2 = list(labs); l2[k], l2[(k + 1) % N] = l2[(k + 1) % N], l2[k]
            x2 = int(''.join(W[a] for a in l2), 2)
            e = eid((x, x2)); rhs[e] = rhs.get(e, 0) + 1.0
    A = sp.csr_matrix((vals, (rows, cols)), shape=(len(eq), nQ + 1))
    b = np.zeros(len(eq));
    for e, v in rhs.items(): b[e] = v
    return A, b


if __name__ == '__main__':
    r, Nfit = int(sys.argv[1]), int(sys.argv[2]); W = sys.argv[3].split(','); d = len(W)
    A, b = build(W, r, Nfit, d)
    if '--herm' in sys.argv:   # impose Q = Q^T (real symmetric => Hermitian) with heavy weight
        R = []; C = []; V = []; k = 0
        for i in range(2 ** r):
            for j in range(i + 1, 2 ** r):
                R += [k, k]; C += [i * 2 ** r + j, j * 2 ** r + i]; V += [10.0, -10.0]; k += 1
        A = sp.vstack([A, sp.csr_matrix((V, (R, C)), shape=(k, A.shape[1]))]).tocsr(); b = np.concatenate([b, np.zeros(k)])
    sol = spl.lsqr(A, b, atol=1e-14, btol=1e-14, iter_lim=200000)
    x = sol[0]
    out = dict(W=W, r=r, Nfit=Nfit, resid_fit=float(np.linalg.norm(A @ x - b)), beta=float(x[-1]))
    Q = x[:-1].reshape(2 ** r, 2 ** r)
    out['Q_herm_dev'] = float(np.abs(Q - Q.T).max())
    for Nc in [int(a) for a in sys.argv[4:] if a != '--herm']:
        A2, b2 = build(W, r, Nc, d)
        # beta scales with ring? beta is a free shift per ring; refit beta only
        xq = x.copy()
        res = A2 @ xq - b2
        # best beta for this ring: residual only on diagonal equations, solve 1-D
        col = A2[:, -1].toarray().ravel()
        res0 = A2[:, :-1] @ xq[:-1] - b2
        bopt = -(col @ res0) / (col @ col)
        out['resid_N%d' % Nc] = float(np.linalg.norm(res0 + col * bopt)); out['beta_N%d' % Nc] = float(bopt)
    print(json.dumps(out), flush=True)
    np.save('/tmp/adv_swapQ.npy', Q)
