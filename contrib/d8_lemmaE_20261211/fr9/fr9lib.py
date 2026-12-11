"""FR9 library: soft/hard mode factorization of twisted fermion-ring traces.

Conventions (match fermionic_ring/README.md):
  ring sites 0..J-1 (n = 1 orbital per cell in these tests), JW cut on bond (J-1, 0).
  F_s multiplies every hop across the cut by -s:  s = +1 antiperiodic, s = -1 periodic.
  sector b = 'A': weight Tr[ e^{-beta H} . ],  b = 'P': weight Tr[ (-1)^N e^{-beta H} . ].
An "elementary factor" is (kind, x, t), kind in {'c','cd'}; its operator is the
Heisenberg operator c_x(t) = e^{tH0} c_x e^{-tH0} (resp. c_x^dagger(t)).
A "word" is a list of elementary factors; its operator is the product in list order.
"""
import numpy as np
from itertools import product

# ---------------------------------------------------------------- one-body
def ring_h(J, s, t=1.0, mu=0.0, t2=0.0, phase_rng=None):
    """Single-particle matrix of H0 = sum_xy h_xy c_x^dag c_y on a ring with twist s.
    -t nn hops, -t2 nnn hops, -mu on site. Hops across the cut get factor (-s)."""
    h = np.zeros((J, J), dtype=complex)
    for x in range(J):
        for d, amp in ((1, t), (2, t2)):
            if amp == 0 or (d == 2 and J < 5):
                continue
            y = (x + d) % J
            sgn = (-s) if y < x else 1.0          # crosses the cut bond (J-1,0)
            h[x, y] += -amp * sgn
            h[y, x] += -amp * sgn
        h[x, x] += -mu
    return h

# ---------------------------------------------------------------- Fock space
def jw_ops(M):
    """Annihilators a_0..a_{M-1} on 2^M Fock space (JW, mode 0 leftmost)."""
    sm = np.array([[0., 1.], [0., 0.]])   # |0><1| in basis (|0>,|1>)
    z = np.diag([1., -1.]); I = np.eye(2)
    ops = []
    for j in range(M):
        o = np.eye(1)
        for i in range(M):
            o = np.kron(o, z if i < j else (sm if i == j else I))
        ops.append(o)
    return ops

def parity_diag(M):
    n = np.array([bin(i).count('1') for i in range(2 ** M)])
    return (-1.0) ** n, n

# ---------------------------------------------------------------- Pfaffian
def pfaffian(A):
    """Pfaffian of a complex antisymmetric matrix (Parlett-Reid style elimination)."""
    A = np.array(A, dtype=complex)
    n = A.shape[0]
    if n % 2:
        return 0.0
    if n == 0:
        return 1.0
    pf = 1.0 + 0j
    for k in range(0, n - 1, 2):
        kp = k + 1 + np.argmax(np.abs(A[k + 1:, k]))
        if kp != k + 1:
            A[[k + 1, kp], :] = A[[kp, k + 1], :]
            A[:, [k + 1, kp]] = A[:, [kp, k + 1]]
            pf *= -1
        if A[k + 1, k] == 0:
            return 0.0
        pf *= A[k, k + 1]
        if k + 2 < n:
            tau = A[k, k + 2:] / A[k, k + 1]
            A[k + 2:, k + 2:] += np.outer(tau, A[k + 2:, k + 1])
            A[k + 2:, k + 2:] -= np.outer(A[k + 2:, k + 1], tau)
    return pf

# ---------------------------------------------------------------- the model
class FreeRing:
    def __init__(self, h, beta):
        self.h = h; self.J = h.shape[0]; self.beta = beta
        self.eps, self.U = np.linalg.eigh(h)            # h = U diag(eps) U^dag
        M = self.J
        self.a = jw_ops(M)                               # mode-basis annihilators a_k
        self.Pd, self.Nd = parity_diag(M)
        # many-body energies of H0 = sum eps_k a_k^dag a_k (diagonal in occupation basis)
        occ = np.array([[(i >> (M - 1 - k)) & 1 for k in range(M)] for i in range(2 ** M)])
        self.E = occ @ self.eps
        # position-space c_x = sum_k U_xk a_k
        self.c = [sum(self.U[x, k] * self.a[k] for k in range(M)) for x in range(M)]

    # ---- exact operator side
    def heis(self, kind, x, t):
        op = self.c[x] if kind == 'c' else self.c[x].conj().T
        return (np.exp(t * self.E)[:, None] * op) * np.exp(-t * self.E)[None, :]

    def trace(self, words_coeffs, b):
        """sum_w coeff_w Tr[ W e^{-beta H0} prod(word w) ] (W = 1 or (-1)^N)."""
        w = np.exp(-self.beta * self.E) * (self.Pd if b == 'P' else 1.0)
        tot = 0j
        for coeff, word in words_coeffs:
            X = np.eye(2 ** self.J, dtype=complex)
            for (kind, x, t) in word:
                X = X @ self.heis(kind, x, t)
            tot += coeff * np.sum(w * np.diag(X))
        return tot

    # ---- factorized side (Theorem S)
    def split(self, delta):
        soft = [k for k in range(self.J) if abs(self.eps[k]) < delta]
        hard = [k for k in range(self.J) if abs(self.eps[k]) >= delta]
        return soft, hard

    def setup_split(self, delta, b):
        soft, hard = self.split(delta)
        self.soft, self.hard, self.b = soft, hard, b
        e = self.eps[hard]; be = self.beta
        sg = -1.0 if b == 'P' else 1.0
        # single-mode weights: Z_k = 1 + sg e^{-beta eps};  w(a a^dag) = 1/Z_k ; w(a^dag a) = sg e^{-beta eps}/Z_k
        self.Zk = 1.0 + sg * np.exp(-be * e)
        self.Z1 = np.prod(self.Zk) if len(hard) else 1.0
        self.aad = 1.0 / self.Zk
        self.ada = sg * np.exp(-be * e) / self.Zk
        m = len(soft)
        self.bops = jw_ops(m) if m else []
        Pd0, _ = parity_diag(m)
        occ = np.array([[(i >> (m - 1 - k)) & 1 for k in range(m)] for i in range(2 ** m)]).reshape(2 ** m, m)
        self.E0 = occ @ self.eps[soft] if m else np.zeros(1)
        self.w0 = np.exp(-be * self.E0) * (Pd0 if b == 'P' else 1.0)
        return soft, hard

    def g1(self, f1, f2):
        """hard 2-point value omega_1(x_1 x_2), product order x_1 then x_2."""
        (k1, x1, t1), (k2, x2, t2) = f1, f2
        H = self.hard; e = self.eps[H]; U = self.U[:, H]
        if k1 == 'c' and k2 == 'cd':
            return np.sum(U[x1] * U[x2].conj() * np.exp(-t1 * e + t2 * e) * self.aad)
        if k1 == 'cd' and k2 == 'c':
            return np.sum(U[x1].conj() * U[x2] * np.exp(t1 * e - t2 * e) * self.ada)
        return 0.0

    def soft_op(self, f):
        kind, x, t = f
        m = len(self.soft)
        op = np.zeros((2 ** m, 2 ** m), dtype=complex)
        for j, k in enumerate(self.soft):
            if kind == 'c':
                op += self.U[x, k] * np.exp(-t * self.eps[k]) * self.bops[j]
            else:
                op += np.conj(self.U[x, k]) * np.exp(t * self.eps[k]) * self.bops[j].conj().T
        return op

    def factorized(self, words_coeffs, delta, b, normalized_only=False):
        """Z_1 * sum over hard/soft assignments: Koszul sign * Pf(g_1) * soft trace."""
        self.setup_split(delta, b)
        m = len(self.soft)
        tot = 0j
        for coeff, word in words_coeffs:
            n = len(word)
            softops = [self.soft_op(f) if m else None for f in word]
            for assign in product((0, 1), repeat=n):     # 1 = hard, 0 = soft
                hard_idx = [i for i in range(n) if assign[i]]
                soft_idx = [i for i in range(n) if not assign[i]]
                if len(hard_idx) % 2 or len(soft_idx) % 2:
                    continue
                if soft_idx and m == 0:
                    continue
                # Koszul sign: pairs (i<j) with i soft, j hard
                ks = 0; nsoft = 0
                for i in range(n):
                    if assign[i]:
                        ks += nsoft
                    else:
                        nsoft += 1
                sign = -1.0 if ks % 2 else 1.0
                k = len(hard_idx)
                A = np.zeros((k, k), dtype=complex)
                for p in range(k):
                    for q in range(p + 1, k):
                        A[p, q] = self.g1(word[hard_idx[p]], word[hard_idx[q]])
                        A[q, p] = -A[p, q]
                pf = pfaffian(A) if k else 1.0
                if pf == 0:
                    continue
                if m:
                    X = np.eye(2 ** m, dtype=complex)
                    for i in soft_idx:
                        X = X @ softops[i]
                    st = np.sum(self.w0 * np.diag(X))
                else:
                    st = 1.0
                tot += coeff * sign * pf * st
        return self.Z1 * tot

    # ---- hard covariance in real time (matrix in x,y), 0 < tau < beta
    def hard_cov(self, tau):
        H = self.hard; e = self.eps[H]; U = self.U[:, H]
        # <T c_x(tau) c_y^dag(0)>_1 = sum_k U_xk conj(U_yk) e^{-tau eps} / Z_k
        return (U * (np.exp(-tau * e) * self.aad)) @ U.conj().T
