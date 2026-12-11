"""Checks for the rank bound on Fermi points of exact one-object sectors (README, claim F1/F2).

(1) Many-body check: a random d=4 NN bond with h|00> = e|00> and the one-particle space
    V1 = span{|a0>,|0a>: a=1,2,3} invariant. On a ring of L=6 the one-particle sector of
    H = sum_i h_{i,i+1} is invariant and its spectrum equals that of the 3x3 Bloch matrix
    E(k) = (L-2) e + P + R + Q e^{ik} + Q^+ e^{-ik},  h|_{V1} = [[P, Q], [Q^+, R]].
(2) Supercell lemma: Bloch matrix H(k) = A + B e^{ik} + B^+ e^{-ik} of size 3p, B nonzero only in
    one 3x3 block (one-site defect over a period-p product background with NN hopping).
    Number of Fermi points (sign changes of sorted bands minus mu over the circle) <= 2 rank B <= 6
    for every p and mu. Random search (incl. hill climbing on the count) never exceeds 6.
(3) Control: B of full rank 3p gives up to 6p.
Runtime: ~16 s.
"""
import numpy as np
import scipy.sparse as sp
rng = np.random.default_rng(7)


def rand_herm(n):
    M = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    return (M + M.conj().T) / 2


# ---------- (1) many-body check ----------
def many_body_check(L=6):
    d = 4
    e = rng.normal()
    h1 = rand_herm(6)          # basis |10>,|20>,|30>,|01>,|02>,|03>
    h2 = rand_herm(9)          # |ab>, a,b>=1
    h = np.zeros((16, 16), complex)
    h[0, 0] = e
    idx1 = [1 * 4 + 0, 2 * 4 + 0, 3 * 4 + 0, 0 * 4 + 1, 0 * 4 + 2, 0 * 4 + 3]
    idx2 = [a * 4 + b for a in range(1, 4) for b in range(1, 4)]
    h[np.ix_(idx1, idx1)] = h1
    h[np.ix_(idx2, idx2)] = h2
    # ring Hamiltonian
    D = d ** L
    H = sp.csr_matrix((D, D), dtype=complex)
    for i in range(L):
        j = (i + 1) % L
        # build h acting on sites i,j via permutation of tensor factors
        perm = [i, j] + [s for s in range(L) if s not in (i, j)]
        Hfull = sp.kron(sp.csr_matrix(h), sp.identity(d ** (L - 2)), format='csr')
        # permute: state index ordering by sites perm -> natural
        states = np.arange(D)
        digits = np.array(np.unravel_index(states, [d] * L))     # natural digits
        pdig = digits[perm]                                     # digits in permuted order
        pidx = np.ravel_multi_index(pdig, [d] * L)
        Pm = sp.csr_matrix((np.ones(D), (pidx, states)), shape=(D, D))
        H = H + Pm.T @ Hfull @ Pm
    # one-particle sector
    one = []
    for j in range(L):
        for a in range(1, 4):
            dig = [0] * L; dig[j] = a
            one.append(np.ravel_multi_index(dig, [d] * L))
    one = np.array(one)
    Hd = H[one][:, :].toarray()
    leak = np.abs(np.delete(Hd, one, axis=1)).max()
    Hs = Hd[:, one]
    ev = np.sort(np.linalg.eigvalsh(Hs))
    P, Q, R = h1[:3, :3], h1[:3, 3:], h1[3:, 3:]
    bl = []
    for n in range(L):
        k = 2 * np.pi * n / L
        E = (L - 2) * e * np.eye(3) + P + R + Q * np.exp(1j * k) + Q.conj().T * np.exp(-1j * k)
        bl += list(np.linalg.eigvalsh(E))
    bl = np.sort(bl)
    return leak, np.abs(ev - bl).max()


# ---------- (2),(3) Fermi point counting ----------
KS = np.linspace(0, 2 * np.pi, 1501)[:-1]


def fermi_count(A, B, mu):
    E = np.exp(1j * KS)[:, None, None]
    Hk = A[None] + B[None] * E + B.conj().T[None] * E.conj()
    ev = np.linalg.eigvalsh(Hk) - mu         # (nk, n) sorted, continuous in k
    s = np.sign(ev)
    return int((s != np.roll(s, -1, axis=0)).sum())


def max_over_mu(A, B):
    E = np.exp(1j * KS)[:, None, None]
    Hk = A[None] + B[None] * E + B.conj().T[None] * E.conj()
    ev = np.linalg.eigvalsh(Hk)
    mus = np.linspace(ev.min(), ev.max(), 200)
    best = 0
    for mu in mus:
        s = np.sign(ev - mu)
        best = max(best, int((s != np.roll(s, -1, axis=0)).sum()))
    return best


def supercell(p, full=False):
    n = 3 * p
    A = rand_herm(n) * rng.uniform(0.1, 3)
    B = np.zeros((n, n), complex)
    if full:
        B = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    else:
        # hop from defect at last site of cell (rows) to first site of next cell (cols)
        B[n - 3:, :3] = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    return A, B


if __name__ == "__main__":
    leak, err = many_body_check(6)
    print(f"(1) L=6 ring: leakage out of one-particle sector {leak:.1e}, |spec - Bloch| {err:.1e}")
    for p in [1, 2, 3, 5, 8]:
        mx = 0
        for t in range(60 if p < 5 else 20):
            A, B = supercell(p)
            mx = max(mx, max_over_mu(A, B))
        # hill climb on the count for this p
        A, B = supercell(p); cur = max_over_mu(A, B)
        for it in range(150 if p < 5 else 40):
            A2 = A + 0.3 * rand_herm(3 * p); B2 = B.copy(); B2[-3:, :3] += 0.3 * rng.normal(size=(3, 3))
            c2 = max_over_mu(A2, B2)
            if c2 >= cur:
                A, B, cur = A2, B2, c2
        mxf = 0
        for t in range(10):
            A, B = supercell(p, full=True)
            mxf = max(mxf, max_over_mu(A, B))
        print(f"(2) p={p}: max #Fermi points, random {mx}, hill-climb {cur} (bound 6);"
              f"  (3) full-rank B control: {mxf} (bound {6*p})")
