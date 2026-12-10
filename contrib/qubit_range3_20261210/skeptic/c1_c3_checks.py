"""C1 (blocking) and C3 (sublattice doubling) exact checks, plus an ED check of the JW map used in c2_freefermion.py."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
rng = np.random.default_rng(7)
I2 = np.eye(2); X = np.array([[0, 1], [1, 0]]); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1., -1])

def place(op, sites, L, k):
    """op on k consecutive (cyclic) sites starting at sites (list) -> full LxL op (dense small L)"""
    # permute: build op on sites list (may wrap)
    d = 2
    full = np.kron(op, np.eye(d ** (L - k))).reshape([d] * (2 * L))
    order = list(sites) + [s for s in range(L) if s not in sites]
    inv = np.argsort(order)
    full = full.transpose(list(inv) + [L + i for i in inv])
    return full.reshape(d ** L, d ** L)

def ring_H(h, L, k, ring=True):
    H = 0
    for i in range(L if ring else L - k + 1):
        H = H + place(h, [(i + s) % L for s in range(k)], L, k)
    return H

def rand_herm(n):
    A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); return (A + A.conj().T) / 2

# ---- C1: range-3 qubit chain -> d=4 NN chain
h3 = rand_herm(8)
hb = np.kron(h3, I2) + np.kron(I2, h3)          # bond on blocks (q0q1)(q2q3)
def ring_H4(hb, N, ring=True):
    # NN chain of d=4 sites, using qubit placement with 2 qubits per block
    H = 0; L = 2 * N
    for j in range(N if ring else N - 1):
        H = H + place(hb, [(2 * j + s) % L for s in range(4)], L, 4)
    return H
for N in (3, 4):
    L = 2 * N
    for ring in (True, False):
        e1 = np.linalg.eigvalsh(ring_H(h3, L, 3, ring)); e2 = np.linalg.eigvalsh(ring_H4(hb, N, ring))
        print(f"C1 L={L} {'ring' if ring else 'open'}: max |spec diff| = {np.max(np.abs(e1 - e2)):.2e}")
# open-chain: identical operator, not just spectrum
print("C1 open L=10 operator identity:", np.abs(ring_H(h3, 10, 3, False) - ring_H4(hb, 5, False)).max())

# ---- C3: h placed on (i,i+2)
h2 = rand_herm(4)
# h_{i,i+2} with identity on middle: kron in order (q_i, q_{i+1}, q_{i+2})
h2t = h2.reshape(2, 2, 2, 2)  # (a,b,a',b')
h3s = np.einsum('abcd,ef->aebcfd', h2t, I2).reshape(8, 8)
for L in (8, 9, 10, 11, 12):
    e = np.sort(np.linalg.eigvalsh(ring_H(h3s, L, 3)))
    if L % 2 == 0:
        p = np.linalg.eigvalsh(ring_H(h2, L // 2, 2))
        pred = np.sort((p[:, None] + p[None, :]).ravel())
        tag = f"two parent rings of {L//2}"
    else:
        pred = np.sort(np.linalg.eigvalsh(ring_H(h2, L, 2)))
        tag = f"ONE parent ring of {L}"
    print(f"C3 L={L}: spectrum = {tag}: max diff {np.max(np.abs(e - pred)):.2e}")

# Casimir reading for C3 with critical-Ising parent h = -(ZZ + (X1+X2)/2), c=1/2, v=2.
# even L: two parent rings of L/2 -> c_eff = 2c = 1; odd L: one ring of L = Z2 permutation-twisted sector,
# c_eff = 2c - 24 h_twist*... = c/2 = 1/4 (h_twist = c/16 per chirality for two copies).
hI = -(np.kron(Z, Z) + 0.5 * (np.kron(X, I2) + np.kron(I2, X)))
hI3 = np.einsum('abcd,ef->aebcfd', hI.reshape(2,2,2,2), I2).reshape(8, 8)
E = {L: ed_E0_sparse(hI3, L, 3) for L in (12, 13, 14, 15, 16, 17, 18)}
for par in (0, 1):
    Ls = [L for L in E if L % 2 == par]
    A = np.array([[L, -np.pi * 4 / (6 * L)] for L in Ls]); b = np.array([E[L] for L in Ls])
    sol = np.linalg.lstsq(A, b, rcond=None)[0]
    print(f"C3 critical Ising on next-nearest pairs, {'even' if par==0 else 'odd'} rings {Ls}: e={sol[0]:.6f} (exact -4/pi={-4/np.pi:.6f}), c_eff with v_phys=4: {sol[1]:.4f}")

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
