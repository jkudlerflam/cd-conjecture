"""C3 Casimir reading (Ising parent on next-nearest pairs, even vs odd rings) and ED check of the JW map in c2_freefermion.py."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
I2 = np.eye(2); X = np.array([[0, 1], [1, 0]]); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1., -1])
def place_sparse(op, sites, L, k):
    dim = 2 ** L; idx = np.arange(dim)
    bits = (idx[:, None] >> (L - 1 - np.array(sites))[None, :]) & 1
    loc = bits @ (1 << np.arange(k - 1, -1, -1))
    rows, cols, vals = [], [], []
    for a in range(2 ** k):
        for b in range(2 ** k):
            v = op[a, b]
            if abs(v) < 1e-14: continue
            sel = loc == b
            new = idx[sel].copy()
            for t, s in enumerate(sites):
                bit_new = (a >> (k - 1 - t)) & 1
                new = (new & ~(1 << (L - 1 - s))) | (bit_new << (L - 1 - s))
            rows.append(new); cols.append(idx[sel]); vals.append(np.full(sel.sum(), v))
    return sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(dim, dim)).tocsr()
def ed_E0_sparse(hloc, L, k):
    H = sum(place_sparse(hloc, [(i + s) % L for s in range(k)], L, k) for i in range(L))
    return sla.eigsh(H, k=1, which='SA')[0][0]
# Casimir reading for C3 with critical-Ising parent h = -(ZZ + (X1+X2)/2) (c=1/2, v=2).
# By the exact identity (c1_c3_checks.py), E0(qubit ring L) = 2 E_par(L/2) (L even) or E_par(L) (L odd).
hI = -(np.kron(Z, Z) + 0.5 * (np.kron(X, I2) + np.kron(I2, X)))
for N in range(6, 11):
    print(f"TFIM ring N={N}: ED {ed_E0_sparse(hI, N, 2):.10f}  formula -2csc(pi/2N) {-2/np.sin(np.pi/(2*N)):.10f}")
hI3 = np.einsum('abcd,ef->aebcfd', hI.reshape(2,2,2,2), I2).reshape(8, 8)
for L in (12, 13):
    print(f"qubit next-nearest TFIM ring L={L}: ED {ed_E0_sparse(hI3, L, 3):.10f}  predicted {(2*(-2/np.sin(np.pi/L)) if L%2==0 else -2/np.sin(np.pi/(2*L))):.10f}")
Epar = lambda N: -2 / np.sin(np.pi / (2 * N))
for par in (0, 1):
    Ls = np.arange(400 + par, 1201, 2)
    E = np.array([2 * Epar(L // 2) if L % 2 == 0 else Epar(L) for L in Ls])
    A = np.stack([Ls, -np.pi * 4 / (6 * Ls)], 1)
    sol = np.linalg.lstsq(A, E, rcond=None)[0]
    print(f"C3 Ising parent on next-nearest pairs, {'even' if par==0 else 'odd'} L: e={sol[0]:.8f} (-4/pi={-4/np.pi:.8f}), Casimir c_eff (v_phys=4) = {sol[1]:.6f}")

# ---- ED check of JW map for TJ chain on open chain: H = sum(XX+YY)_{i,i+1} + t2 (XZX+YZY)_{i,i+2}
def tj_ed(L, t1, t2):
    H = sp.csr_matrix((2 ** L, 2 ** L))
    for i in range(L - 1):
        H = H + t1 * (place_sparse(np.kron(X, X) + np.kron(Y, Y), [i, i + 1], L, 2))
    for i in range(L - 2):
        H = H + t2 * (place_sparse(np.kron(np.kron(X, Z), X) + np.kron(np.kron(Y, Z), Y), [i, i + 1, i + 2], L, 3))
    return sla.eigsh(H.tocsr(), k=1, which='SA')[0][0]
def tj_ff(L, t1, t2):
    # Majorana open chain using the same A_s as c2_freefermion.py: A_s[a,b]=2t, A_s[b,a]=-2t
    A = np.zeros((2 * L, 2 * L))
    for s, t in ((1, t1), (2, t2)):
        for j in range(L - s):
            A[2 * j, 2 * (j + s) + 1] += 2 * t; A[2 * (j + s) + 1, 2 * j] -= 2 * t
            A[2 * j + 1, 2 * (j + s)] -= 2 * t; A[2 * (j + s), 2 * j + 1] += 2 * t
    w = np.linalg.eigvalsh(1j * A)
    return -0.5 * np.sum(w[w > 0])   # H=(i/4) g^T A g -> E0 = -(1/2) sum_{eps>0} eps ... checked numerically below
for t2 in (0.5, 1.5):
    print(f"JW check open L=12 t2={t2}: ED {tj_ed(12, 1, t2):.8f}  free-fermion {tj_ff(12, 1, t2):.8f}")
