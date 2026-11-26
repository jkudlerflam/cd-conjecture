#!/usr/bin/env python3
"""Staggered-chirality correlator <kap_i kap_j>, kap_j = X_j Y_{j+2} - Y_j X_{j+2} = 2i (sp_j sm_{j+2} - sm_j sp_{j+2}) (sp = |up><dn|),
on a stored real right-canonical MPS (staggered gauge leaves kap unchanged).  The order parameter of the chirality-locked phase
next to the c ~ 2 wedge of the four-term chain (REPORT 9.212).  Reference i = L/2 - 2 - s for s in (0, 8, 24, 56), all j >= i + 3.
usage: python kappa.py ckpt.npz out.json | test"""
import sys, json, numpy as np
SP = np.array([[0, 1.], [0, 0]]); SM = SP.T.copy(); I2 = np.eye(2)
def opA(A, O): return np.einsum('ts,asb->atb', O, A)
def prop(E, A, O=None):
    B = A if O is None else opA(A, O); Dl, _, Dr = A.shape
    return A.reshape(Dl * 2, Dr).T @ (E @ B.reshape(Dl, 2 * Dr)).reshape(Dl * 2, Dr)
def measure(M, refs):
    L = len(M); Eid = np.ones((1, 1)); rows = {}; out = {i: {} for i in refs}; one = {}
    # kap as 2i(A - B), A = sp_j sm_{j+2}, B = sm_j sp_{j+2}; <kap kap> = -4 <(A-B)(A-B)>
    for k in range(L):
        A = M[k]
        # close: value of (A - B) starting at k, against each open row; needs sites k, k+1, k+2 -> do by right blocks
        if k + 2 < L:
            def Rblock(O1, O2):
                R = None
                for q in (k + 2, k + 1, k):
                    T = opA(M[q], O2 if q == k + 2 else O1 if q == k else I2); Dl, _, Dr = M[q].shape
                    X = T if R is None else (T.reshape(Dl * 2, Dr) @ R.T).reshape(Dl, 2, -1)
                    R = M[q].reshape(Dl, -1) @ X.reshape(Dl, -1).T
                return R
            Rk = Rblock(SP, SM) - Rblock(SM, SP)
            one[k] = float(np.sum(Eid * Rk))
            for (i, t), E in rows.items():
                if t == 'done' and k >= i + 3:
                    out[i][k] = -4 * float(np.sum(E * Rk))
        new = {}
        for (i, t), E in rows.items():
            if t == 'done':
                new[(i, t)] = prop(E, A)
        for i in refs:
            if k == i:
                new[(i, 'a')] = prop(Eid, A, SP); new[(i, 'b')] = prop(Eid, A, SM)
            if k == i + 1:
                new[(i, 'a')] = prop(rows[(i, 'a')], A); new[(i, 'b')] = prop(rows[(i, 'b')], A)
            if k == i + 2:
                new[(i, 'done')] = prop(rows[(i, 'a')], A, SM) - prop(rows[(i, 'b')], A, SP)
        rows = new; Eid = prop(Eid, A)
    return out, one
if __name__ == '__main__':
    if sys.argv[1] == 'test':
        sys.path.insert(0, 'lib'); import z2dmrg as Z
        L = 12; psi = Z.random_mps(L, 0, D0=12, seed=7, dtype=float); M = psi.M
        v = np.ones((1, 1))
        for A in M: v = np.tensordot(v, A, ([v.ndim - 1], [0]))
        v = v.reshape(-1)
        def op(d):
            w = v.reshape([2] * L).astype(complex)
            for k, O in d.items(): w = np.moveaxis(np.tensordot(O, w, ([1], [k])), 0, k)
            return w.reshape(-1)
        X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]])
        def kap(j): return [(1, {j: X, j + 2: Y}), (-1, {j: Y, j + 2: X})]
        out, one = measure(M, [1, 2])
        err = 0
        for i in (1, 2):
            for j, val in out[i].items():
                ex = sum(a * b * np.vdot(v, op({**d1, **d2})) for a, d1 in kap(i) for b, d2 in kap(j) if not set(d1) & set(d2))
                # Y = i(sm - sp) in this basis? check numerically against the operator form instead
                err = max(err, abs(ex - val))
        print('kappa test max err %.1e' % err)
    else:
        z = np.load(sys.argv[1]); L = len([k for k in z.files if k.startswith('M')]); M = [z['M%d' % j] for j in range(L)]
        refs = [L // 2 - 2 - s for s in (0, 8, 24, 56) if L // 2 - 2 - s >= 8]
        out, one = measure(M, refs)
        json.dump(dict(L=L, refs=refs, kk={str(i): sorted(out[i].items()) for i in refs}, one=sorted(one.items())), open(sys.argv[2], 'w'))
        for i in refs:
            r = np.array([j - i for j in sorted(out[i])]); v = np.array([out[i][j] for j in sorted(out[i])])
            print('i=%d' % i, ' '.join('r=%d:%.2e' % (rr, abs(vv)) for rr, vv in zip(r, v) if rr in (4, 8, 16, 32, 48, 64, 96, 128)))
