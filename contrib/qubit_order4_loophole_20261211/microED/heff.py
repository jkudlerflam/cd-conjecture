"""Exact low-band effective Hamiltonians from ED (no perturbation theory).

band_sector: eigenpairs of the low band in momentum sector k, either by dense ED of H_K or by
exact Feshbach partitioning onto the blockade space P (Q = states with an adjacent pair,
H_QQ >= 1 - O(eps)); the Q-resolvent is applied by Jacobi-preconditioned block CG, the energy
dependence is linearised about sigma (error (E-sigma)^2 * O(eps^2), checked).
des Cloizeaux: H_dC = U E U^dag, U = A (A^dag A)^{-1/2}, A = P4 components of band eigenvectors
(normalised in the full space).  This is the canonical (Schrieffer-Wolff) effective
Hamiltonian on P4; it is basis-independent given P4."""
import numpy as np, time
from scipy import sparse
from ed import Momentum, blockade, bond_eps


def block_cg(M, Bm, dinv, tol=1e-14, maxit=500):
    X = np.zeros_like(Bm); R = Bm.copy(); Z = dinv[:, None]*R; P = Z.copy()
    rz = np.einsum('ij,ij->j', R.conj(), Z).real
    b0 = np.linalg.norm(Bm, axis=0); b0[b0 == 0] = 1
    for it in range(maxit):
        AP = M @ P
        alpha = rz/np.einsum('ij,ij->j', P.conj(), AP).real
        X += alpha*P; R -= alpha*AP
        res = np.linalg.norm(R, axis=0)/b0
        if res.max() < tol:
            break
        Z = dinv[:, None]*R
        rz2 = np.einsum('ij,ij->j', R.conj(), Z).real
        P = Z + (rz2/rz)*P; rz = rz2
    return X, it, res.max()


def band_sector(mom, k, h, s, isP4, method='dense', sigma=0., chunk=150, tol=1e-14):
    L = mom.L
    Hk, reps, pers = mom.H_K(k, h, s)
    p4 = np.array([isP4(r) for r in reps], bool)
    n4 = int(p4.sum())
    info = {'k': k, 'dim': len(reps), 'n4': n4}
    if n4 == 0:
        return None, info
    if method == 'dense':
        e, v = np.linalg.eigh(Hk.toarray())
        info['next'] = float(e[n4]) if len(e) > n4 else None
        return (e[:n4], v[p4, :n4], reps[p4], pers[p4]), info
    Pm = blockade(reps, L)
    iP = np.flatnonzero(Pm); iQ = np.flatnonzero(~Pm)
    Hk = Hk.tocsr()
    HPP = Hk[iP][:, iP].toarray(); HQP = Hk[iQ][:, iP].tocsr(); HQQ = Hk[iQ][:, iQ].tocsr()
    M = (HQQ - sigma*sparse.identity(len(iQ))).tocsr()
    dinv = 1/M.diagonal().real
    X = np.zeros((len(iQ), len(iP)), complex); its = 0; res = 0
    for c0 in range(0, len(iP), chunk):
        Bm = HQP[:, c0:c0+chunk].toarray()
        Xc, it, r = block_cg(M, Bm, dinv, tol=tol)
        X[:, c0:c0+chunk] = Xc; its = max(its, it); res = max(res, r)
    # (sigma - HQQ)^{-1} = -X  ->  A(sigma) = HPP - HQP^dag X ; dA/dE = -X^dag X
    A = HPP - HQP.conj().T @ X
    B = X.conj().T @ X
    A = (A + A.conj().T)/2; B = (B + B.conj().T)/2
    Mt = np.eye(len(iP)) + B
    # generalised eigenproblem A x = (E - sigma) ... : A(E) = A(sigma) - (E-sigma) B
    # => (A + sigma B) x = E (1 + B) x
    from scipy.linalg import eigh
    e, x = eigh(A + sigma*B, Mt)
    info.update(cg_its=its, cg_res=res, dimP=len(iP), next=float(e[n4]))
    p4P = p4[iP]
    return (e[:n4], x[p4P, :n4], reps[iP][p4P], pers[iP][p4P]), info


def des_cloizeaux(e, A):
    U, sv, Vh = np.linalg.svd(A)
    W = U @ Vh  # = A (A^dag A)^{-1/2}
    return (W*e) @ W.conj().T, sv.min()


class RealSpace:
    """Collect H_dC per sector and reconstruct real-space elements on P4 configurations."""
    def __init__(self, L):
        self.L = L; self.sec = {}

    def add(self, k, H, reps, pers):
        self.sec[k] = (H, {int(r): i for i, r in enumerate(reps)}, pers)

    def elem(self, c2, c1, mom):
        """<c2|H|c1> for occupation configurations c1, c2 in P4."""
        L = self.L
        r1, j1 = mom.rep_of[c1], mom.shift_of[c1]; r2, j2 = mom.rep_of[c2], mom.shift_of[c2]
        tot = 0j
        for k, (H, idx, pers) in self.sec.items():
            if r1 in idx and r2 in idx:
                i1, i2 = idx[r1], idx[r2]
                tot += np.exp(-2j*np.pi*k*(j2-j1)/L)*H[i2, i1]/np.sqrt(pers[i1]*pers[i2])
        return tot
