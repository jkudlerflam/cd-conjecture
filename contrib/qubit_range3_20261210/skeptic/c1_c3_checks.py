"""C1 (blocking) and C3 (sublattice doubling) exact checks, (Casimir and JW checks: c3_casimir_jw.py)."""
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

