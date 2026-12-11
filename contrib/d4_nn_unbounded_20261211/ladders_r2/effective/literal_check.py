"""Independent literal check: full 2L-qubit ladder ring (own construction, not bond()) vs lad.py leading model.
H = sum_x [P_A(x,x+1) + P_B(x,x+1)] + r^6 sum_x [tau(s+_A s-_B + h.c.) + W nA nB + Vp nA(x)nB(x+1) + Vm nB(x)nA(x+1)
     + X(|B_x A_x+1><A_x B_x+1| + h.c.)],  P = |psi><psi|, psi = q r^2|00> - r|01> + r|10> + |11>, q = tan^2(pi/m).
Compares the lowest nlev literal levels / r^6 with the lowest effective levels (all N, contents, T^m momenta).
usage: python3 literal_check.py m L 'json pars' nlev r1,r2,..."""
import sys, json, itertools
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
from lad import Model, compositions
m, L = int(sys.argv[1]), int(sys.argv[2]); pars = json.loads(sys.argv[3]); nlev = int(sys.argv[4])
rs = [float(x) for x in sys.argv[5].split(',')]
assert m in (3, 4)
q = float(np.tan(np.pi / m) ** 2)
nq = 2 * L; dim = 1 << nq
A = lambda x: 2 * (x % L); B = lambda x: 2 * (x % L) + 1
states = np.arange(dim, dtype=np.int64)
bit = lambda s, j: (s >> j) & 1


def two_qubit_term(M, i, j):
    """M (4x4) on qubits (i,j), basis index 2*n_i + n_j."""
    ni, nj = bit(states, i), bit(states, j); col = 2 * ni + nj
    base = states & ~((1 << i) | (1 << j))
    R, C, V = [], [], []
    for row in range(4):
        v = M[row, col]; nzm = v != 0
        R.append((base | ((row >> 1) << i) | ((row & 1) << j))[nzm]); C.append(states[nzm]); V.append(v[nzm])
    return sparse.coo_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))), shape=(dim, dim)).tocsr()


tau, W, Vp, Vm, X = (pars.get(k, 0.0) for k in ('tau', 'W', 'Vp', 'Vm', 'X'))
O = np.zeros((4, 4)); O[1, 2] = O[2, 1] = tau; O[3, 3] = W            # rung (A,B): |nA nB>
Dp = np.zeros((4, 4)); Dp[3, 3] = 1.0                                  # n n
Xm = np.zeros((4, 4)); Xm[1, 2] = Xm[2, 1] = X                         # on (A_x, A_x+1)?? built below explicitly
H0 = sparse.csr_matrix((dim, dim)); H6 = sparse.csr_matrix((dim, dim))
for x in range(L):
    for leg in (A, B):
        for r_ in [None]:
            pass
Hp = {}
def legP(r):
    psi = np.array([q * r * r, -r, r, 1.0]); return np.outer(psi, psi)
# r-independent pieces of P: P = sum_{k} r^k P_k ; build P_k matrices
P_k = {}
for kk in range(0, 9):
    P_k[kk] = np.zeros((4, 4))
vec = {0: np.array([0, 0, 0, 1.0]), 1: np.array([0, -1.0, 1.0, 0]), 2: np.array([q, 0, 0, 0])}
for a in vec:
    for b in vec:
        P_k[a + b] += np.outer(vec[a], vec[b])
legterms = {kk: sum((two_qubit_term(P_k[kk], A(x), A(x + 1)) + two_qubit_term(P_k[kk], B(x), B(x + 1)))
                    for x in range(L)) for kk in range(5) if np.any(P_k[kk])}
for x in range(L):
    H6 = H6 + two_qubit_term(O, A(x), B(x))
    H6 = H6 + Vp * (two_qubit_term(Dp, A(x), B(x + 1))) + Vm * (two_qubit_term(Dp, B(x), A(x + 1)))
    # X: |B_x A_x+1><A_x B_x+1| + h.c. : 4-qubit move on (A_x,B_x,A_x+1,B_x+1): (1,0,0,1) <-> (0,1,1,0)
    if X:
        qs = [A(x), B(x), A(x + 1), B(x + 1)]
        occ = [bit(states, j) for j in qs]
        s1 = (occ[0] == 1) & (occ[1] == 0) & (occ[2] == 0) & (occ[3] == 1)
        s2 = (occ[0] == 0) & (occ[1] == 1) & (occ[2] == 1) & (occ[3] == 0)
        flip = sum(1 << j for j in qs)
        R = np.concatenate([states[s1] ^ flip, states[s2] ^ flip]); C = np.concatenate([states[s1], states[s2]])
        H6 = H6 + X * sparse.coo_matrix((np.ones(len(R)), (R, C)), shape=(dim, dim)).tocsr()
# effective spectrum
M = Model(m, L, tau=tau, W=W, Vp=Vp, Vm=Vm, X=X)
t = M.t
eff = []
for N in range(0, 2 * (L // m) + 1):
    for c in compositions(N, m):
        for k in range(L // m):
            Hk = M.H(c, k)
            if Hk is not None: eff += list(np.linalg.eigvalsh(Hk.toarray()))
eff = np.sort(eff)[:nlev]
print('m', m, 'L', L, 'pars (absolute, leading-order units)', pars, 'effective lowest', np.round(eff, 5))
for r in rs:
    H = sum(r ** kk * Hk for kk, Hk in legterms.items()) + r ** 6 * H6
    w = np.sort(eigsh(H, k=nlev + 4, sigma=(min(eff[0], 0) * 1.3 - 5) * r ** 6, which='LM', tol=1e-13)[0])[:nlev]
    err = np.abs(w / r ** 6 - eff)
    print('r %.3f  literal/r^6' % r, np.round(w / r ** 6, 5), ' max|diff| %.4f' % err.max(), flush=True)
