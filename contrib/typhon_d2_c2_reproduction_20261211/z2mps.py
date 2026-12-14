"""Z2-parity block-sparse MPS / two-site DMRG for nearest-neighbour qubit chains.

Written from scratch for this reproduction (Claude Opus 5.5 subagent, 2026-12-11).  It shares no code with
codex/work_C190/z2dmrg.py, its GPU port, or TeNPy: own MPO, own block bookkeeping, own Lanczos, own sweeps,
own canonical form and measurements.  Only numpy / scipy.linalg are used.

Conventions
-----------
* Site basis |0> = (Z = +1) "empty", |1> = (Z = -1) "particle".  Pauli X, Y, Z standard
  (Y = [[0,-i],[i,0]]).  b = |0><1| annihilates a particle, b^dag = |1><0|, n = |1><1|.
* Every bond index carries a Z2 label p = parity of the number of particles on the sites to its left.
  The left boundary has p = 0, the right boundary p = P (the total-parity sector, P = 0 even, 1 odd).
  P = 0 <-> prod_j Z_j = +1.
* MPS tensor of site i: dict {(p, s): array (D_i[p], D_{i+1}[p ^ s])}.
* MPO (lower-triangular, finite-state automaton): indices 0 = start, 1 = X, 2 = Y, 3 = Z, 4 = done.
  W[(a, b)] is a 2x2 operator; index parity par = (0, 1, 1, 0, 0).
* Environments: dict a -> dict p_ket -> array (bra, ket) of shape (D[p ^ par[a]], D[p]); the string 'I'
  stands for an identity matrix (start index on the left / done index on the right, exact for
  left- / right-canonical tensors).
"""
import time
import numpy as np
import scipy.linalg as sla

I2 = np.eye(2, dtype=complex)
PX = np.array([[0, 1], [1, 0]], dtype=complex)
PY = np.array([[0, -1j], [1j, 0]], dtype=complex)
PZ = np.diag([1.0, -1.0]).astype(complex)
BOP = np.array([[0, 1], [0, 0]], dtype=complex)     # b
BDOP = BOP.T.copy()                                  # b^dag
NOP = np.diag([0.0, 1.0]).astype(complex)            # n
PAULI = {'X': PX, 'Y': PY, 'Z': PZ}
PPAR = {'X': 1, 'Y': 1, 'Z': 0}


# ----------------------------------------------------------------------------------------------------------
# MPO
# ----------------------------------------------------------------------------------------------------------
class MPO:
    """Nearest-neighbour H = sum_j sum_{ab} J[ab] s^a_j s^b_{j+1} + sum_j sum_a h[a] s^a_j + L*shift."""

    def __init__(self, J, h, shift=0.0):
        for k, v in J.items():
            if v != 0 and PPAR[k[0]] != PPAR[k[1]]:
                raise ValueError('bond term %s breaks Z2 parity' % k)
        for k, v in h.items():
            if v != 0 and PPAR[k] != 0:
                raise ValueError('field %s breaks Z2 parity' % k)
        self.J, self.h, self.shift = dict(J), dict(h), float(shift)
        self.dim = 5
        self.start, self.end = 0, 4
        self.par = [0, 1, 1, 0, 0]
        W = {(0, 0): I2.copy(), (4, 4): I2.copy()}
        onsite = shift * I2 + sum(v * PAULI[k] for k, v in h.items())
        W[(0, 4)] = onsite
        for ia, a in enumerate('XYZ', start=1):
            W[(0, ia)] = PAULI[a].copy()
            op = sum(J.get(a + b, 0.0) * PAULI[b] for b in 'XYZ')
            W[(ia, 4)] = np.asarray(op, dtype=complex) * np.ones((2, 2)) if np.isscalar(op) else op
        self.W = {k: v for k, v in W.items() if np.max(np.abs(v)) > 0}
        self._two_site()

    def shifted(self, de):
        """Same Hamiltonian plus de * identity per site."""
        return MPO(self.J, self.h, self.shift + de)

    def _two_site(self):
        """O[a,c] = sum_b W[a,b] (x) W[b,c], stored as terms grouped by (c, s1', s2')."""
        terms = {}
        for (a, b), w1 in self.W.items():
            for (b2, c), w2 in self.W.items():
                if b2 != b:
                    continue
                for s1p in range(2):
                    for s1 in range(2):
                        if w1[s1p, s1] == 0:
                            continue
                        for s2p in range(2):
                            for s2 in range(2):
                                if w2[s2p, s2] == 0:
                                    continue
                                key = (c, s1p, s2p)
                                k2 = (a, s1, s2)
                                terms.setdefault(key, {})
                                terms[key][k2] = terms[key].get(k2, 0) + w1[s1p, s1] * w2[s2p, s2]
        self.O = {k: [(a, s1, s2, cf) for (a, s1, s2), cf in v.items() if abs(cf) > 0] for k, v in terms.items()}
        # Preconditioner H0: the part of the two-site problem that is diagonal in (s1, s2) and in the parity
        # sectors, split into  A_L(s1) (x) 1 + 1 (x) A_R(s2) + const(s1, s2).
        PL = {(s1, s2): {} for s1 in range(2) for s2 in range(2)}
        PR = {(s1, s2): {} for s1 in range(2) for s2 in range(2)}
        PC = {(s1, s2): 0.0 for s1 in range(2) for s2 in range(2)}
        for (c, s1p, s2p), lst in self.O.items():
            for (a, s1, s2, cf) in lst:
                if s1 != s1p or s2 != s2p or self.par[a] or self.par[c]:
                    continue
                if a == self.start and c == self.end:
                    PC[(s1, s2)] += cf.real
                elif c == self.end:
                    PL[(s1, s2)][a] = PL[(s1, s2)].get(a, 0) + cf
                elif a == self.start:
                    PR[(s1, s2)][c] = PR[(s1, s2)].get(c, 0) + cf
        for s1 in range(2):
            assert PL[(s1, 0)] == PL[(s1, 1)]
            assert PR[(0, s1)] == PR[(1, s1)]
        self.PL = {s1: PL[(s1, 0)] for s1 in range(2)}
        self.PR = {s2: PR[(0, s2)] for s2 in range(2)}
        self.PC = PC

    def squared(self):
        """Generic MPO object for H^2 (index (a, a') -> 5a + a')."""
        return ProductMPO(self, self)


class ProductMPO:
    def __init__(self, m1, m2):
        n = m2.dim
        self.dim = m1.dim * n
        self.start = m1.start * n + m2.start
        self.end = m1.end * n + m2.end
        self.par = [m1.par[a // n] ^ m2.par[a % n] for a in range(self.dim)]
        W = {}
        for (a, b), w1 in m1.W.items():
            for (a2, b2), w2 in m2.W.items():
                op = w1 @ w2
                if np.max(np.abs(op)) > 0:
                    W[(a * n + a2, b * n + b2)] = op
        self.W = W


def model(spec):
    """Build the MPO from a model spec dict: {'J': {...}, 'h': {...}} or a named model."""
    name = spec.get('name')
    if name == 'p153c':
        w = np.exp(1.53j) / 80
        Jx, Jy, Jz, D, hz = (1 + w.real) / 2, (-1 + w.real) / 2, 10.0, w.imag / 2, -19.97589125
        J = {'XX': Jx, 'YY': Jy, 'XY': D, 'YX': -D, 'ZZ': Jz}
        h = {'Z': hz}
    elif name == 'sym40_n316':
        J = {'XX': 0.5, 'YY': -0.5, 'XY': 1 / 160, 'YX': -1 / 160, 'ZZ': 10.0}
        h = {'Z': -19.976047250613814}
    elif name == 'fourterm':
        d, hh = spec['delta'], spec['hfield']
        J = {'XY': (1 + d) / 2, 'YX': (1 - d) / 2, 'ZZ': 1.0}
        h = {'Z': -hh}
    elif name == 'xx2':  # two decoupled XX legs would need nnn; not supported here
        raise ValueError('xx2 needs next-nearest-neighbour terms')
    elif name == 'xx1':  # free-fermion control: -(XX+YY)/2 - mu * n  ->  hopping 1, c = 1
        mu = spec.get('mu', 1.0)
        J = {'XX': -0.5, 'YY': -0.5}
        h = {'Z': mu / 2}      # -mu n = -mu (1 - Z)/2 = const + (mu/2) Z
    else:
        J, h = spec['J'], spec['h']
    if 'hz_override' in spec:
        h = dict(h)
        h['Z'] = spec['hz_override']
    # shift so that the empty state has energy ~ 0 (better conditioned local problems)
    shift = -(J.get('ZZ', 0.0) + h.get('Z', 0.0))
    return MPO(J, h, shift), J, h, shift


# ----------------------------------------------------------------------------------------------------------
# block MPS
# ----------------------------------------------------------------------------------------------------------
def _sector_counts(L, P, i):
    """Max dimension of sector p at bond i (i sites to the left)."""
    out = []
    for p in (0, 1):
        if i == 0:
            nl = 1 if p == 0 else 0
        else:
            nl = 2 ** min(i - 1, 60)
        r = L - i
        if r == 0:
            nr = 1 if p == P else 0
        else:
            nr = 2 ** min(r - 1, 60)
        out.append(min(nl, nr))
    return out


class MPS:
    def __init__(self, L, P):
        self.L, self.P = L, P
        self.D = [[0, 0] for _ in range(L + 1)]
        self.A = [dict() for _ in range(L)]

    def copy(self):
        m = MPS(self.L, self.P)
        m.D = [list(d) for d in self.D]
        m.A = [{k: v.copy() for k, v in a.items()} for a in self.A]
        return m

    def blocks(self, i):
        """Keys (p, s) of site i with nonzero dimensions."""
        return [(p, s) for p in (0, 1) for s in (0, 1) if self.D[i][p] > 0 and self.D[i + 1][p ^ s] > 0]

    @staticmethod
    def random(L, P, chi, rng):
        m = MPS(L, P)
        for i in range(L + 1):
            mx = _sector_counts(L, P, i)
            m.D[i] = [min(mx[0], max(chi // 2, 1)), min(mx[1], max(chi // 2, 1))]
        for i in range(L):
            for (p, s) in m.blocks(i):
                sh = (m.D[i][p], m.D[i + 1][p ^ s])
                m.A[i][(p, s)] = rng.standard_normal(sh) + 1j * rng.standard_normal(sh)
        m.right_canonicalize()
        return m

    @staticmethod
    def product(occ, P):
        L = len(occ)
        if sum(occ) % 2 != P:
            raise ValueError('occupation parity does not match sector')
        m = MPS(L, P)
        p = 0
        m.D[0] = [1, 0]
        for i, s in enumerate(occ):
            q = p ^ s
            m.D[i + 1] = [1 if q == 0 else 0, 1 if q == 1 else 0]
            m.A[i][(p, s)] = np.ones((1, 1), dtype=complex)
            p = q
        return m

    def right_canonicalize(self):
        """Exact right-canonical form (QR from the right); site 0 normalized."""
        L = self.L
        for i in range(L - 1, 0, -1):
            for p in (0, 1):
                if self.D[i][p] == 0:
                    continue
                keys = [s for s in (0, 1) if (p, s) in self.A[i]]
                if not keys:
                    self.D[i][p] = 0
                    for s in (0, 1):
                        self.A[i - 1].pop((p ^ s, s), None)
                    continue
                M = np.hstack([self.A[i][(p, s)] for s in keys])
                Q, R = np.linalg.qr(M.conj().T)          # M = R^H Q^H
                k = Q.shape[1]
                Qh = Q.conj().T
                off = 0
                for s in keys:
                    w = self.A[i][(p, s)].shape[1]
                    self.A[i][(p, s)] = Qh[:, off:off + w]
                    off += w
                Rh = R.conj().T                            # (D_i[p], k)
                for s in (0, 1):
                    q = p ^ s
                    if (q, s) in self.A[i - 1]:
                        self.A[i - 1][(q, s)] = self.A[i - 1][(q, s)] @ Rh
                self.D[i][p] = k
            _rescale(self.A[i - 1])          # one common factor per site: avoids overflow at large L
        nrm = np.sqrt(sum(np.vdot(v, v).real for v in self.A[0].values()))
        for k in self.A[0]:
            self.A[0][k] = self.A[0][k] / nrm
        return nrm

    def left_canonicalize(self):
        L = self.L
        for i in range(L - 1):
            for p in (0, 1):            # right sector of site i
                if self.D[i + 1][p] == 0:
                    continue
                keys = [(q, s) for s in (0, 1) for q in (p ^ s,) if (q, s) in self.A[i]]
                M = np.vstack([self.A[i][k] for k in keys])
                Q, R = np.linalg.qr(M)
                off = 0
                for k in keys:
                    h = self.A[i][k].shape[0]
                    self.A[i][k] = Q[off:off + h, :]
                    off += h
                for s in (0, 1):
                    if (p, s) in self.A[i + 1]:
                        self.A[i + 1][(p, s)] = R @ self.A[i + 1][(p, s)]
                self.D[i + 1][p] = Q.shape[1]
            _rescale(self.A[i + 1])
        nrm = np.sqrt(sum(np.vdot(v, v).real for v in self.A[L - 1].values()))
        for k in self.A[L - 1]:
            self.A[L - 1][k] = self.A[L - 1][k] / nrm
        return nrm

    def schmidt_form(self, cut=1e-15):
        """Bring to exact right-canonical form with Schmidt values lam[i] = [arr_p0, arr_p1] on every bond.
        Singular values below `cut` are dropped (no other truncation)."""
        self.left_canonicalize()
        L = self.L
        lam = [None] * (L + 1)
        lam[0] = [np.ones(self.D[0][0]), np.ones(self.D[0][1])]
        lam[L] = [np.ones(self.D[L][0]), np.ones(self.D[L][1])]
        for i in range(L - 1, 0, -1):
            newlam = [np.zeros(0), np.zeros(0)]
            for p in (0, 1):
                if self.D[i][p] == 0:
                    continue
                keys = [s for s in (0, 1) if (p, s) in self.A[i]]
                M = np.hstack([self.A[i][(p, s)] for s in keys])
                U, S, Vh = _svd(M)
                k = int(np.sum(S > cut))
                U, S, Vh = U[:, :k], S[:k], Vh[:k, :]
                off = 0
                for s in keys:
                    w = self.A[i][(p, s)].shape[1]
                    self.A[i][(p, s)] = Vh[:, off:off + w]
                    off += w
                US = U * S[None, :]
                for s in (0, 1):
                    q = p ^ s
                    if (q, s) in self.A[i - 1]:
                        self.A[i - 1][(q, s)] = self.A[i - 1][(q, s)] @ US
                self.D[i][p] = k
                newlam[p] = S
            lam[i] = newlam
        nrm = np.sqrt(sum(np.vdot(v, v).real for v in self.A[0].values()))
        for k in self.A[0]:
            self.A[0][k] = self.A[0][k] / nrm
        for i in range(1, L):
            t = np.sqrt(sum(np.sum(x ** 2) for x in lam[i]))
            lam[i] = [x / t for x in lam[i]]
        self.A = [{k: v for k, v in a.items() if v.size > 0} for a in self.A]
        self.lam = lam
        return lam

    def entropies(self):
        """von Neumann entropy (natural log) at bonds 1..L-1 (needs schmidt_form)."""
        out = []
        for i in range(1, self.L):
            s2 = np.concatenate([x ** 2 for x in self.lam[i]])
            s2 = s2[s2 > 1e-300]
            out.append(float(-np.sum(s2 * np.log(s2))))
        return out

    def save(self, fn, extra=None):
        d = {'L': self.L, 'P': self.P, 'D': np.array(self.D)}
        for i, a in enumerate(self.A):
            for (p, s), v in a.items():
                if not (v.flags.c_contiguous or v.flags.f_contiguous) and v.ndim == 2 and v.strides[0] == v.itemsize:
                    v = np.asfortranarray(v)     # column-major view (row block of an F-ordered SVD factor): keep the
                                                 # memory order, so BLAS sees the same layout after a reload
                d['A_%d_%d_%d' % (i, p, s)] = v
        if extra is not None:
            d['extra'] = np.array(extra)
        tmp = fn + '.tmp.npz'
        np.savez(tmp, **d)
        import os
        os.replace(tmp, fn)

    @staticmethod
    def load(fn):
        z = np.load(fn, allow_pickle=False)
        L, P = int(z['L']), int(z['P'])
        m = MPS(L, P)
        m.D = [list(map(int, r)) for r in z['D']]
        for key in z.files:
            if key.startswith('A_'):
                _, i, p, s = key.split('_')
                m.A[int(i)][(int(p), int(s))] = z[key]
        extra = str(z['extra']) if 'extra' in z.files else None
        return m, extra


def _rescale(site):
    t = np.sqrt(sum(np.vdot(v, v).real for v in site.values()))
    if t > 0:
        for k in site:
            site[k] = site[k] / t


def _svd(M):
    try:
        return sla.svd(M, full_matrices=False, lapack_driver='gesdd')
    except (np.linalg.LinAlgError, ValueError):
        return sla.svd(M, full_matrices=False, lapack_driver='gesvd')


# ----------------------------------------------------------------------------------------------------------
# environments
# ----------------------------------------------------------------------------------------------------------
def _mm(Lm, X):
    return X if isinstance(Lm, str) else Lm @ X


def update_left(Lenv, Ai, mpo, Dnext, canonical=True):
    """Left environment at bond i+1 from bond i and site tensor Ai."""
    par = mpo.par
    T = {}
    for a, Ld in Lenv.items():
        for p, Lm in Ld.items():
            for s in (0, 1):
                if (p, s) in Ai:
                    T[(a, p, s)] = _mm(Lm, Ai[(p, s)])
    U = {}
    for (a, b), op in mpo.W.items():
        if canonical and a == mpo.start and b == mpo.start:
            continue
        if a not in Lenv:
            continue
        for sp in (0, 1):
            for s in (0, 1):
                c = op[sp, s]
                if c == 0:
                    continue
                for p in Lenv[a]:
                    t = T.get((a, p, s))
                    if t is None:
                        continue
                    q = p ^ par[a]
                    key = (b, q, sp)
                    if key in U:
                        U[key] += c * t
                    else:
                        U[key] = c * t
    new = {}
    for (b, q, sp), Um in U.items():
        if (q, sp) not in Ai:
            continue
        pk = q ^ sp ^ par[b]
        val = Ai[(q, sp)].conj().T @ Um
        new.setdefault(b, {})
        if pk in new[b]:
            new[b][pk] = new[b][pk] + val
        else:
            new[b][pk] = val
    if canonical:
        new[mpo.start] = {p: 'I' for p in (0, 1) if Dnext[p] > 0}
    return new


def update_right(Renv, Bi, mpo, Dprev, canonical=True):
    """Right environment at bond i from bond i+1 and site tensor Bi (keys (p_left, s))."""
    par = mpo.par
    T = {}   # (b, p_left, s) -> R[b][p^s] @ B[(p,s)]^T   shape (D_bra_right, D_left)
    for b, Rd in Renv.items():
        for (p, s), Bm in Bi.items():
            pr = p ^ s
            if pr in Rd:
                T[(b, p, s)] = _mm(Rd[pr], Bm.T)
    U = {}
    for (a, b), op in mpo.W.items():
        if canonical and a == mpo.end and b == mpo.end:
            continue
        if b not in Renv:
            continue
        for sp in (0, 1):
            for s in (0, 1):
                c = op[sp, s]
                if c == 0:
                    continue
                for p in (0, 1):
                    t = T.get((b, p, s))
                    if t is None:
                        continue
                    q = p ^ par[a]
                    key = (a, q, sp, p)
                    if key in U:
                        U[key] += c * t
                    else:
                        U[key] = c * t
    new = {}
    for (a, q, sp, p), Um in U.items():
        if (q, sp) not in Bi:
            continue
        val = Bi[(q, sp)].conj() @ Um
        new.setdefault(a, {})
        if p in new[a]:
            new[a][p] = new[a][p] + val
        else:
            new[a][p] = val
    if canonical:
        new[mpo.end] = {p: 'I' for p in (0, 1) if Dprev[p] > 0}
    return new


def expectation_mpo(mps, mpo):
    """<psi|MPO|psi> by a full contraction from the left (no canonical assumption)."""
    Lenv = {mpo.start: {0: np.ones((1, 1), dtype=complex)}}
    for i in range(mps.L):
        Lenv = update_left(Lenv, mps.A[i], mpo, mps.D[i + 1], canonical=False)
    return complex(Lenv.get(mpo.end, {}).get(mps.P, np.zeros((1, 1)))[0, 0])


# ----------------------------------------------------------------------------------------------------------
# Lanczos
# ----------------------------------------------------------------------------------------------------------
def lanczos(Aop, v0, tol, max_krylov=40, max_mv=400):
    """Lowest eigenpair of a Hermitian operator, Lanczos with full reorthogonalization and restarts.
    Returns (E, v, residual, n_matvec)."""
    n = v0.size
    v = v0 / np.linalg.norm(v0)
    nmv = 0
    m = min(max_krylov, n)
    E, res = None, np.inf
    while True:
        V = np.empty((m, n), dtype=complex)
        V[0] = v
        alpha, beta = [], []
        k_used = 0
        y = np.array([1.0])
        for k in range(m):
            w = Aop(V[k])
            nmv += 1
            a = np.vdot(V[k], w).real
            alpha.append(a)
            w = w - a * V[k]
            if k > 0:
                w = w - beta[-1] * V[k - 1]
            # full reorthogonalization (twice)
            for _ in range(2):
                w = w - V[:k + 1].T @ (V[:k + 1].conj() @ w)
            b = np.linalg.norm(w)
            if k == 0:
                theta, Y = np.array([alpha[0]]), np.array([[1.0]])
            else:
                theta, Y = sla.eigh_tridiagonal(np.array(alpha), np.array(beta))
            E = theta[0]
            y = Y[:, 0]
            res = abs(b * y[-1])
            k_used = k + 1
            if res < tol or b < 1e-14 or k + 1 == m or nmv >= max_mv:
                break
            beta.append(b)
            V[k + 1] = w / b
        v = V[:k_used].T @ y
        v /= np.linalg.norm(v)
        if res < tol or nmv >= max_mv or k_used == n:
            break
        if b < 1e-14:
            break
    return E, v, res, nmv


def davidson(Aop, v0, prec, tol, mmax=28, keep=3, max_mv=500):
    """Lowest eigenpair by Davidson; prec(r, theta) approximates (H0 - theta)^-1 r.
    Preallocated basis, projected matrix updated incrementally.  Returns (E, v, residual, n_matvec)."""
    n = v0.size
    mmax = min(mmax, n)
    V = np.empty((mmax, n), dtype=complex)
    AV = np.empty((mmax, n), dtype=complex)
    Hs = np.zeros((mmax, mmax), dtype=complex)
    V[0] = v0 / np.linalg.norm(v0)
    AV[0] = Aop(V[0])
    Hs[0, 0] = np.vdot(V[0], AV[0]).real
    k = 1
    nmv = 1
    while True:
        w, Y = np.linalg.eigh(Hs[:k, :k])
        theta, y = w[0], Y[:, 0]
        x = y @ V[:k]
        r = y @ AV[:k] - theta * x
        rn = np.linalg.norm(r)
        if rn < tol or nmv >= max_mv or k >= n:
            return float(theta), x / np.linalg.norm(x), float(rn), nmv
        if k >= mmax:
            kk = min(keep, k)
            Yk = Y[:, :kk]
            V[:kk] = Yk.T @ V[:k]
            AV[:kk] = Yk.T @ AV[:k]
            Hs[:] = 0
            Hs[np.arange(kk), np.arange(kk)] = w[:kk]
            k = kk
        t = prec(r, theta)
        for _ in range(2):
            t = t - V[:k].T @ (V[:k].conj() @ t)
        nt = np.linalg.norm(t)
        if nt < 1e-12:
            t = r - V[:k].T @ (V[:k].conj() @ r)
            nt = np.linalg.norm(t)
            if nt < 1e-14:
                return float(theta), x / np.linalg.norm(x), float(rn), nmv
        V[k] = t / nt
        AV[k] = Aop(V[k])
        nmv += 1
        col = V[:k + 1].conj() @ AV[k]
        Hs[:k + 1, k] = col
        Hs[k, :k] = col[:k].conj()
        Hs[k, k] = col[k].real
        k += 1

# ----------------------------------------------------------------------------------------------------------
# two-site DMRG
# ----------------------------------------------------------------------------------------------------------
class DMRG:
    def __init__(self, mps, mpo, log=print, next_bond=None):
        """next_bond=None: mps is right-canonical with the centre on site 0 (start of a sweep).
        next_bond=n: mid-sweep state, sites < n left-canonical, sites > n+1 right-canonical (see rebuild_mid)."""
        self.mps, self.mpo, self.log = mps, mpo, log
        L = mps.L
        self.Lenv = [None] * (L + 1)
        self.Renv = [None] * (L + 1)
        self.Lenv[0] = {mpo.start: {0: 'I'}}
        self.Renv[L] = {mpo.end: {mps.P: 'I'}}
        if next_bond is None:
            self.rebuild_right()
        else:
            self.rebuild_mid(next_bond)

    def rebuild_right(self):
        """Assumes mps is right-canonical with the centre on site 0."""
        m = self.mps
        for i in range(1, m.L + 1):
            self.Lenv[i] = None          # stale left environments are not kept (memory)
        for i in range(m.L - 1, 0, -1):
            self.Renv[i] = update_right(self.Renv[i + 1], m.A[i], self.mpo, m.D[i])

    def rebuild_mid(self, n):
        """Environments for optimizing bond n (sites n, n+1) in the middle of a sweep, in either direction:
        sites 0..n-1 left-canonical, sites n+2..L-1 right-canonical.  Builds Lenv[1..n] and Renv[n+2..L-1] with
        the same update_left / update_right calls, on the same tensors, as the uninterrupted sweep did."""
        m = self.mps
        for i in range(1, m.L + 1):
            self.Lenv[i] = None
        for i in range(0, m.L):
            self.Renv[i] = None
        for i in range(0, n):
            self.Lenv[i + 1] = update_left(self.Lenv[i], m.A[i], self.mpo, m.D[i + 1])
        for i in range(m.L - 1, n + 1, -1):
            self.Renv[i] = update_right(self.Renv[i + 1], m.A[i], self.mpo, m.D[i])

    # ---- theta helpers
    def _theta(self, i):
        m = self.mps
        th = {}
        for pl in (0, 1):
            if m.D[i][pl] == 0:
                continue
            for s1 in (0, 1):
                a1 = m.A[i].get((pl, s1))
                if a1 is None:
                    continue
                pm = pl ^ s1
                for s2 in (0, 1):
                    a2 = m.A[i + 1].get((pm, s2))
                    if a2 is None:
                        continue
                    th[(pl, s1, s2)] = a1 @ a2
        return th

    def _keys(self, i):
        m = self.mps
        ks = []
        for pl in (0, 1):
            for s1 in (0, 1):
                for s2 in (0, 1):
                    pr = pl ^ s1 ^ s2
                    if m.D[i][pl] > 0 and m.D[i + 2][pr] > 0:
                        ks.append((pl, s1, s2))
        return ks

    def _matvec_blocks(self, th, Lenv, Renv):
        mpo = self.mpo
        par = mpo.par
        X = {}
        for a, Ld in Lenv.items():
            for (pl, s1, s2), t in th.items():
                Lm = Ld.get(pl)
                if Lm is not None:
                    X[(a, pl, s1, s2)] = _mm(Lm, t)
        out = {}
        for c, Rd in Renv.items():
            for (plp, s1p, s2p) in th.keys():
                prp = plp ^ s1p ^ s2p
                pr = prp ^ par[c]
                Rm = Rd.get(pr)
                if Rm is None:
                    continue
                Y = None
                for (a, s1, s2, cf) in mpo.O.get((c, s1p, s2p), ()):
                    x = X.get((a, plp ^ par[a], s1, s2))
                    if x is None:
                        continue
                    Y = cf * x if Y is None else Y + cf * x
                if Y is None:
                    continue
                val = Y if isinstance(Rm, str) else Y @ Rm.T
                key = (plp, s1p, s2p)
                if key in out:
                    out[key] += val
                else:
                    out[key] = val
        return out

    def _preconditioner(self, keys, shapes, offs, Lenv, Renv, sigma=1e-3):
        """Block preconditioner: on block (pl, s1, s2) solve (A_L + A_R^T + c - theta) t = r exactly, where A_L is the
        left-block Hamiltonian plus the left-env terms diagonal in s1, A_R likewise on the right."""
        mpo = self.mpo
        cacheL, cacheR = {}, {}

        def eig_side(env, p, s, table, dim):
            A = np.zeros((dim, dim), dtype=complex)
            for a, cf in table[s].items():
                m = env.get(a, {}).get(p)
                if m is None:
                    continue
                if isinstance(m, str):
                    A[np.diag_indices(dim)] += cf
                else:
                    A += cf * m
            A = (A + A.conj().T) / 2
            return np.linalg.eigh(A)

        data = []
        for (pl, s1, s2), sh in zip(keys, shapes):
            pr = pl ^ s1 ^ s2
            if (pl, s1) not in cacheL:
                cacheL[(pl, s1)] = eig_side(Lenv, pl, s1, mpo.PL, sh[0])
            if (pr, s2) not in cacheR:
                cacheR[(pr, s2)] = eig_side(Renv, pr, s2, mpo.PR, sh[1])
            eL, UL = cacheL[(pl, s1)]
            eR, VR = cacheR[(pr, s2)]
            data.append((eL[:, None] + eR[None, :] + mpo.PC[(s1, s2)], UL, VR))

        def prec(r, theta):
            t = np.empty_like(r)
            for j, sh in enumerate(shapes):
                den, UL, VR = data[j]
                rb = r[offs[j]:offs[j + 1]].reshape(sh)
                X = UL.conj().T @ rb @ VR.conj()
                d = den - theta
                X = X / np.where(d < sigma, sigma, d)
                t[offs[j]:offs[j + 1]] = (UL @ X @ VR.T).ravel()
            return t
        return prec

    def _diag_blocks(self, keys, shapes, Lenv, Renv):
        mpo = self.mpo
        par = mpo.par
        out = []
        for (pl, s1, s2), sh in zip(keys, shapes):
            pr = pl ^ s1 ^ s2
            d = np.zeros(sh)
            for c, Rd in Renv.items():
                if par[c] != 0 or pr not in Rd:
                    continue
                Rm = Rd[pr]
                rdg = np.ones(sh[1]) if isinstance(Rm, str) else np.real(np.diag(Rm))
                for (a, t1, t2, cf) in mpo.O.get((c, s1, s2), ()):
                    if par[a] != 0 or t1 != s1 or t2 != s2:
                        continue
                    Lm = Lenv.get(a, {}).get(pl)
                    if Lm is None:
                        continue
                    ldg = np.ones(sh[0]) if isinstance(Lm, str) else np.real(np.diag(Lm))
                    d += np.real(cf) * np.outer(ldg, rdg)
            out.append(d.ravel())
        return np.concatenate(out) if out else np.zeros(0)

    def optimize_bond(self, i, chi, tol, direction, noise=0.0, rng=None, cut=1e-13):
        m = self.mps
        keys = self._keys(i)
        th = self._theta(i)
        shapes = [(m.D[i][k[0]], m.D[i + 2][k[0] ^ k[1] ^ k[2]]) for k in keys]
        sizes = [a * b for a, b in shapes]
        offs = np.concatenate([[0], np.cumsum(sizes)]).astype(int)

        def tovec(d):
            v = np.zeros(offs[-1], dtype=complex)
            for j, k in enumerate(keys):
                if k in d:
                    v[offs[j]:offs[j + 1]] = d[k].ravel()
            return v

        def fromvec(v):
            return {k: v[offs[j]:offs[j + 1]].reshape(shapes[j]) for j, k in enumerate(keys)}

        Lenv, Renv = self.Lenv[i], self.Renv[i + 2]
        v0 = tovec(th)
        if np.linalg.norm(v0) < 1e-12:
            v0 = (rng or np.random.default_rng(0)).standard_normal(v0.size).astype(complex)
        prec = self._preconditioner(keys, shapes, offs, Lenv, Renv)
        E, v, res, nmv = davidson(lambda x: tovec(self._matvec_blocks(fromvec(x), Lenv, Renv)), v0, prec, tol)
        th = fromvec(v)
        trunc = self._split(i, th, chi, direction, noise, rng, cut)
        if direction == 'right':
            self.Lenv[i + 1] = update_left(self.Lenv[i], m.A[i], self.mpo, m.D[i + 1])
        else:
            self.Renv[i + 1] = update_right(self.Renv[i + 2], m.A[i + 1], self.mpo, m.D[i + 1])
        return E, trunc, res, nmv

    def _split(self, i, th, chi, direction, noise, rng, cut):
        m = self.mps
        Dl, Dr = m.D[i], m.D[i + 2]
        mats, svds, rowinfo, colinfo = {}, {}, {}, {}
        for mid in (0, 1):
            rows = [(pl, pl ^ mid) for pl in (0, 1) if Dl[pl] > 0]
            cols = [(s2, mid ^ s2) for s2 in (0, 1) if Dr[mid ^ s2] > 0]
            if not rows or not cols:
                continue
            nr = sum(Dl[pl] for pl, _ in rows)
            nc = sum(Dr[pr] for _, pr in cols)
            M = np.zeros((nr, nc), dtype=complex)
            r0 = 0
            for pl, s1 in rows:
                c0 = 0
                for s2, pr in cols:
                    blk = th.get((pl, s1, s2))
                    if blk is not None:
                        M[r0:r0 + Dl[pl], c0:c0 + Dr[pr]] = blk
                    c0 += Dr[pr]
                r0 += Dl[pl]
            mats[mid] = M
            rowinfo[mid], colinfo[mid] = rows, cols
            if noise > 0:
                Mn = M + noise * np.linalg.norm(M) / np.sqrt(M.size) * (
                    rng.standard_normal(M.shape) + 1j * rng.standard_normal(M.shape))
                svds[mid] = _svd(Mn)
            else:
                svds[mid] = _svd(M)
        allS = np.concatenate([svds[k][1] for k in svds]) if svds else np.zeros(0)
        tot = float(sum(np.vdot(M, M).real for M in mats.values()))
        order = np.sort(allS)[::-1]
        keep_n = min(chi, int(np.sum(order > cut * np.sqrt(tot))))
        keep_n = max(keep_n, 1)
        thr = order[keep_n - 1]
        kept = {}
        nk = 0
        for mid in svds:
            S = svds[mid][1]
            k = int(np.sum(S >= thr))
            kept[mid] = k
            nk += k
        # resolve ties beyond chi
        while nk > keep_n:
            mid = max(kept, key=lambda q: kept[q])
            kept[mid] -= 1
            nk -= 1
        newA_l = {}
        newA_r = {}
        normsq = 0.0
        for mid in svds:
            k = kept[mid]
            U, S, Vh = svds[mid]
            M = mats[mid]
            if direction == 'right':
                Uk = U[:, :k]
                C = Uk.conj().T @ M if noise > 0 else S[:k, None] * Vh[:k, :]
                Lk, Rk = Uk, C
            else:
                Vk = Vh[:k, :]
                C = M @ Vk.conj().T if noise > 0 else U[:, :k] * S[None, :k]
                Lk, Rk = C, Vk
            normsq += float(np.vdot(Rk if direction == 'right' else Lk, Rk if direction == 'right' else Lk).real)
            r0 = 0
            for pl, s1 in rowinfo[mid]:
                if k > 0:
                    newA_l[(pl, s1)] = Lk[r0:r0 + Dl[pl], :]
                r0 += Dl[pl]
            c0 = 0
            for s2, pr in colinfo[mid]:
                if k > 0:
                    newA_r[(mid, s2)] = Rk[:, c0:c0 + Dr[pr]]
                c0 += Dr[pr]
        nrm = np.sqrt(normsq)
        if direction == 'right':
            newA_r = {k: v / nrm for k, v in newA_r.items()}
        else:
            newA_l = {k: v / nrm for k, v in newA_l.items()}
        m.A[i] = newA_l
        m.A[i + 1] = newA_r
        m.D[i + 1] = [kept.get(0, 0), kept.get(1, 0)]
        self.last_S = {mid: svds[mid][1][:kept[mid]] for mid in svds}
        return max(0.0, 1.0 - normsq / tot) if tot > 0 else 0.0

    def sweep(self, chi, tol, noise=0.0, rng=None, state=None, hook=None):
        """One right sweep and one left sweep.  Returns dict with energy, max truncation, residual, matvecs,
        and the bond entropies from the left sweep (exact Schmidt values at the moment of each split).

        state: None for a fresh sweep, or the JSON-serialisable progress dict passed to `hook` (resume in the middle
        of a sweep; the DMRG object must then have been built with next_bond=state['next']).
        hook(state): called after every bond except the last, with the progress of this sweep:
          dir ('right'/'left': direction of the next bond), next (next bond), tr, res, nmv, E, S, t (seconds so far).
        Environments that are stale (to the right of the centre in a right sweep, to the left in a left sweep) are
        freed as the sweep passes; the numbers are unchanged by this."""
        L = self.mps.L
        if state is None:
            st = dict(dir='right', next=0, tr=0.0, res=0.0, nmv=0, E=None, S=[0.0] * (L - 1), t=0.0)
        else:
            st = dict(state)
            st['S'] = list(state['S'])
        t0 = time.time() - st['t']
        if L < 2:
            raise ValueError('L >= 2 needed')
        while True:
            i, d = st['next'], st['dir']
            E, tr, res, nmv = self.optimize_bond(i, chi, tol, d, noise, rng)
            st['tr'], st['res'], st['nmv'], st['E'] = max(st['tr'], tr), max(st['res'], res), st['nmv'] + nmv, float(E)
            if d == 'right':
                if i + 2 < L:
                    self.Renv[i + 2] = None
                if i == L - 2:
                    st['dir'], st['next'] = 'left', L - 2
                else:
                    st['next'] = i + 1
            else:
                s2 = np.concatenate([x ** 2 for x in self.last_S.values()])
                s2 = s2 / s2.sum()
                s2 = s2[s2 > 1e-300]
                st['S'][i] = float(-np.sum(s2 * np.log(s2)))
                if i > 0:
                    self.Lenv[i] = None
                if i == 0:
                    break
                st['next'] = i - 1
            if hook is not None:
                st['t'] = time.time() - t0
                hook(st)
        return dict(E=st['E'], trunc=st['tr'], res=st['res'], nmv=st['nmv'], t=time.time() - t0,
                    Dmax=max(max(d) for d in self.mps.D), S=st['S'])


# ----------------------------------------------------------------------------------------------------------
# measurements on a Schmidt-form MPS (all sites right-canonical, lam on every bond)
# ----------------------------------------------------------------------------------------------------------
OPPAR = lambda O: 0 if (O[0, 1] == 0 and O[1, 0] == 0) else 1


def _start_env(mps, i):
    return {p: np.diag(mps.lam[i][p] ** 2).astype(complex) for p in (0, 1) if mps.D[i][p] > 0}, 0


def _transfer(mps, i, E, q, O=None):
    """Push E (dict ket-sector -> (bra, ket) matrix, bra sector = ket ^ q) through site i with operator O."""
    A = mps.A[i]
    po = 0 if O is None else OPPAR(O)
    new = {}
    for (p, s), Bk in A.items():
        Em = E.get(p)
        if Em is None:
            continue
        sp = s ^ po
        c = (1.0 if sp == s else 0.0) if O is None else O[sp, s]
        if c == 0:
            continue
        Bb = A.get((p ^ q, sp))
        if Bb is None:
            continue
        val = c * (Bb.conj().T @ (Em @ Bk))
        pk = p ^ s
        if pk in new:
            new[pk] = new[pk] + val
        else:
            new[pk] = val
    return new, q ^ po


def _close(E, q):
    if q != 0:
        return 0.0
    return complex(sum(np.trace(v) for v in E.values()))


def expect_string(mps, ops):
    """<prod_k O_k> for ops = {site: 2x2 op}."""
    sites = sorted(ops)
    E, q = _start_env(mps, sites[0])
    for i in range(sites[0], sites[-1] + 1):
        E, q = _transfer(mps, i, E, q, ops.get(i))
    return _close(E, q)


def scan(mps, left, right, j_list):
    """<L R_j> for a left operator string `left` ({site: op}) and a right string given as {offset: op},
    evaluated with the right string starting at each j in j_list (all j beyond the left string)."""
    ls = sorted(left)
    E, q = _start_env(mps, ls[0])
    pos = ls[0]
    for i in range(ls[0], ls[-1] + 1):
        E, q = _transfer(mps, i, E, q, left.get(i))
    pos = ls[-1] + 1
    out = []
    roff = sorted(right)
    for j in sorted(j_list):
        while pos < j:
            E, q = _transfer(mps, pos, E, q)
            pos += 1
        E2, q2 = E, q
        for k in range(roff[-1] + 1):
            if j + k >= mps.L:
                E2 = None
                break
            E2, q2 = _transfer(mps, j + k, E2, q2, right.get(k))
        out.append(np.nan if E2 is None else _close(E2, q2))
    return out
