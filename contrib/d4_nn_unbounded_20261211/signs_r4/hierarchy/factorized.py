"""J -> 0+ limit of the SU(n) t-J ground state on an OPEN chain (Ogata-Shiba factorisation, exact in degenerate
perturbation theory at fixed L): psi = Phi_FF(x_1..x_N) * chi_SU(n)(sigma_1..sigma_N), with Phi the free spinless
fermion ground state (hard-core NN hopping on an open chain is free fermions; labels ride along and never pass) and
chi the ground state of the squeezed SU(n) Heisenberg chain sum_i J_i (P_{i,i+1} - 1), J_i > 0 (bulk-uniform; we use
J_i = 1, the Friedel modulation of J_i is neglected [heuristic]).
Block entropy of sites [0, l):   S(l) = S_FF(l) + sum_m p_m(l) S_spin(m)       [exact identity for a product
of a charge state and a squeezed-spin state: Schmidt blocks are labelled by the particle number m in the block].
p_m(l): particle-number distribution in the block (Poisson-binomial over the eigenvalues of the block correlation
matrix); S_spin(m): entanglement of the first m squeezed spins (DMRG of the SU(n) chain, open).
usage: python factorized.py n L N chi"""
import sys, json, time
from common import *
import warnings; warnings.filterwarnings('ignore')
from dmrg import BondModel, _init_psi
from tenpy.algorithms import dmrg as tdmrg


def su_n_spin_entropies(n, N, chi):
    d = n
    P = np.zeros((d * d, d * d))
    for a in range(d):
        for b in range(d):
            P[b * d + a, a * d + b] = 1
    h = P - np.eye(d * d)
    q = np.eye(d, dtype=int)
    M = BondModel(h, d, N, bc='open', bc_MPS='finite', qloc=q)
    init = [i % n for i in range(N)]
    psi = _init_psi(M, d, N, 'finite', 0, init)
    pars = dict(trunc_params=dict(chi_max=chi, svd_min=1e-12), mixer=True, max_trunc_err=1.0,
                max_E_err=1e-10, max_S_err=1e-6, max_sweeps=40, min_sweeps=6)
    info = tdmrg.run(psi, M, pars)
    S = np.concatenate([[0.0], psi.entanglement_entropy(), [0.0]])   # S_spin(m), m = 0..N
    return S, float(np.real(info['E'])) - M.const * M.nbonds


def ff_block(L, N):
    H = -np.eye(L, k=1) - np.eye(L, k=-1)
    w, U = np.linalg.eigh(H); C = U[:, :N] @ U[:, :N].T
    out = []
    for l in range(1, L):
        nu = np.clip(np.linalg.eigvalsh(C[:l, :l]), 0, 1)
        e = nu[(nu > 1e-13) & (nu < 1 - 1e-13)]
        Sff = float(-(e * np.log(e) + (1 - e) * np.log(1 - e)).sum())
        p = np.array([1.0])
        for v in nu:
            p = np.convolve(p, [1 - v, v])
        out.append((Sff, p))
    return out


if __name__ == '__main__':
    n, L, N, chi = map(int, sys.argv[1:5])
    t0 = time.time()
    Ss, Es = su_n_spin_entropies(n, N, chi)
    ff = ff_block(L, N)
    S = np.array([Sff + float((p[:N + 1] * Ss[:len(p[:N + 1])]).sum()) for Sff, p in ff])
    Sff = np.array([x[0] for x in ff])
    Sspin_only = Ss[1:-1]
    print(json.dumps(dict(n=n, L=L, N=N, chi=chi, c_total=obc_c(S, L), c_charge=obc_c(Sff, L),
                          c_spin_squeezed=obc_c(Sspin_only, N), E_spin=Es, S=S.tolist(), t=time.time() - t0)), flush=True)
