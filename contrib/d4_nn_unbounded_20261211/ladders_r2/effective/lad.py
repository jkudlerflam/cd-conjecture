r"""Fast ED of leading two-leg residue-ladder label models, general period m (round-2 'effective' workstream).

Claude Opus 5.5 for Sal Pace, 2026-12-11.

Model (all energies in the leading-order coefficient, i.e. units of r^6 for m=3,4 and r^8 for m=5,6):
  H = sum_{legs} [ t * L_graph + sum_{consecutive gaps g} U(g) + like/unlike knobs ]
      + tau * sum_x (s+_A s-_B + h.c.) + sum_{x,y} C(|x-y|) n_A,x n_B,y  - mu N
  on the constrained space: each leg is a ring of L sites, consecutive particles at cyclic gaps g not in F_m.
  L_graph = graph Laplacian of allowed hops by +-m (degree - adjacency); hop amplitude is -t.
  For m=3,4 this equals the literal leading model of DERIVATION.md eq. (1) (checked in tests.py against leading.py);
  in K-form H_leg = K_m + 2tN.  For m=5,6: F_m = {1..8}\{m}, t_m from HIGHER_ORDER.md (19), single-residue blocks are
  exactly the SWAP Laplacian (V_diag=0, as proved there); the unlike-gap potentials: literal values from vdiag_m56.py (kappa=None), or phenomenological kappa.
Phases: optional species twist phi[a] (flux for residue a), spread uniformly: every hop by +m of a residue-a particle
  picks up exp(i phi[a] m / L).  Conserved: residue content (N_0..N_{m-1}), T^m momentum.
"""
import numpy as np
from numba import njit
from scipy import sparse
from scipy.sparse.linalg import eigsh

T5 = 2048 / (3 * (123 + 55 * np.sqrt(5)))
T6 = 832 / 2187


def params(m, kappa=None):
    """Literal (m=3,4) or partly phenomenological (m>=5) leg parameters. Returns dict with t, F, U(table)."""
    G = 40
    U = np.zeros(G)
    if m == 4:
        t = 1.0; F = [1, 2, 3]
        U[5], U[6], U[7] = 16 / 3, 20 / 3, 2.0
    elif m == 3:
        t = 128 / 3; F = [1, 2, 4]
        U[5] = U[7] = 2 * t; U[8] = 8.0
    else:
        t = {5: T5, 6: T6}.get(m, 1.0)
        F = [f for f in range(1, max(9, m)) if f != m]
        if kappa is None and m in (5, 6):
            # literal order-r^8 pair potentials (units of t_m) from vdiag_m56.py (open L=15 / L=16 Schur hierarchy);
            # gaps beyond 14 (m=5) / 15 (m=6) not computed -> truncated to zero
            tab = {5: {9: 2.200271, 11: 2.265283, 12: 2.779508, 13: 2.350447, 14: 0.135560},
                   6: {9: 11.384615, 10: 7.724455, 11: 2.203441, 13: 2.210989, 14: 2.474725, 15: 0.440873}}[m]
            for g, v in tab.items():
                U[g] = v * t
        else:
            k = 0.0 if kappa is None else kappa
            # phenomenological: kappa*t on each unlike consecutive gap between m and 2m (minimal unlike gaps)
            for g in range(m + 1, 2 * m):
                if g not in F:
                    U[g] = k * t
    return dict(m=m, t=t, F=F, U=U)


@njit(cache=True)
def rot(s, k, L):
    k = k % L
    if k == 0:
        return s
    mask = (np.int64(1) << L) - 1
    return ((s << k) | (s >> (L - k))) & mask


@njit(cache=True)
def valid(s, L, Farr):
    for j in range(L):
        if (s >> j) & 1:
            for f in Farr:
                if (s >> ((j + f) % L)) & 1:
                    return False
    return True


def leg_states(L, m, F, nmax):
    """All valid cyclic leg bitmasks with <= nmax particles, sorted."""
    Farr = np.array(F, dtype=np.int64)
    out = []
    gmin = min(g for g in range(1, L + 1) if g not in F)

    def grow(xs, s):
        out.append(s)
        if len(xs) == nmax:
            return
        start = xs[-1] + gmin if xs else 0
        for j in range(start, L):
            if xs and (j - xs[-1]) in F:
                continue
            if xs and (xs[0] + L - j) < gmin:
                break
            s2 = s | (1 << j)
            if xs and ((xs[0] + L - j) in F):
                # wrap-gap forbidden now, but may still be fine? no: xs[0] is first, j would be last so far;
                # later particles go beyond j, so the wrap gap only shrinks: check at completion instead
                pass
            grow(xs + [j], s2)
    grow([], 0)
    arr = np.array(sorted(set(out)), dtype=np.int64)
    ok = np.array([valid(np.int64(s), L, Farr) for s in arr])
    return arr[ok]


@njit(cache=True)
def popcount(s):
    c = 0
    while s:
        s &= s - 1
        c += 1
    return c


@njit(cache=True)
def content_code(s, L, m, base):
    code = 0
    for j in range(L):
        if (s >> j) & 1:
            code += base ** (j % m)
    return code


@njit(cache=True)
def legdiag(s, L, m, t, Farr, U, lam_like, lam_un, Uun_maxg):
    """t*degree + sum_consecutive U(g) + lam_like*#(like gap m) + lam_un*#(unlike gaps < Uun_maxg)."""
    occ = np.empty(64, np.int64); n = 0
    for j in range(L):
        if (s >> j) & 1:
            occ[n] = j; n += 1
    e = 0.0
    if n == 0:
        return 0.0
    for i in range(n):
        j = occ[i]
        g = (occ[(i + 1) % n] - j) % L
        if n == 1:
            g = L
        if g < U.shape[0]:
            e += U[g]
        if g == m:
            e += lam_like
        elif g < Uun_maxg and g % m != 0:
            e += lam_un
        # degree: hops +-m
        for d in (m, -m):
            k = (j + d) % L
            if not ((s >> k) & 1):
                s2 = s ^ (np.int64(1) << j) ^ (np.int64(1) << k)
                if valid(s2, L, Farr):
                    e += t
    return e


def build_basis(L, m, F, cont):
    N = sum(cont); base = N + 1
    st = leg_states(L, m, F, N)
    codes = np.array([content_code(np.int64(s), L, m, base) for s in st])
    target = sum(c * base ** a for a, c in enumerate(cont))
    from collections import defaultdict
    byc = defaultdict(list)
    for i, c in enumerate(codes):
        byc[int(c)].append(i)
    pa, pb = [], []
    for ca, la in byc.items():
        cb = target - ca
        if cb in byc:
            # check componentwise nonneg: decode
            okc = True; x, y = ca, cb
            for a in range(m):
                if x % base + y % base != cont[a]:
                    okc = False; break
                x //= base; y //= base
            if not okc:
                continue
            lb = byc[cb]
            for i in la:
                pa += [i] * len(lb); pb += lb
    pa = np.array(pa, np.int64); pb = np.array(pb, np.int64)
    A = st[pa]; B = st[pb]
    order = np.lexsort((B, A))
    return st, A[order], B[order]


@njit(cache=True)
def find(A, B, a, b):
    lo, hi = 0, A.shape[0]
    while lo < hi:
        mid = (lo + hi) // 2
        if A[mid] < a or (A[mid] == a and B[mid] < b):
            lo = mid + 1
        else:
            hi = mid
    if lo < A.shape[0] and A[lo] == a and B[lo] == b:
        return lo
    return -1


@njit(cache=True)
def canon(a, b, L, m):
    """representative under T^m (shift by m rungs, both legs); returns rep a,b, shift, period(in units of m)."""
    M = L // m
    ba, bb, bk = a, b, 0
    per = M
    for k in range(1, M + 1):
        a2 = rot(a, k * m, L); b2 = rot(b, k * m, L)
        if a2 == a and b2 == b and k < per:
            per = k
            break
    for k in range(1, per):
        a2 = rot(a, k * m, L); b2 = rot(b, k * m, L)
        if a2 < ba or (a2 == ba and b2 < bb):
            ba, bb, bk = a2, b2, k
    return ba, bb, bk, per


@njit(cache=True)
def reps(A, B, L, m, kidx):
    M = L // m
    keep = np.zeros(A.shape[0], np.bool_)
    per = np.zeros(A.shape[0], np.int64)
    for i in range(A.shape[0]):
        ra, rb, k, p = canon(A[i], B[i], L, m)
        if ra == A[i] and rb == B[i]:
            # momentum compatibility: k*p must be multiple of M
            if (kidx * p) % M == 0:
                keep[i] = True
                per[i] = p
    return keep, per


@njit(cache=True)
def build_k(RA, RB, per, L, m, t, Farr, U, tau, Ctab, lam_like, lam_un, Uun_maxg, mu, kidx, phi, X):
    """Momentum-k Hamiltonian among representatives. Returns COO arrays (complex)."""
    M = L // m
    n = RA.shape[0]
    Nmax = popcount(RA[0]) + popcount(RB[0]) if n > 0 else 0
    cap = n * (7 * Nmax + 2)
    rows = np.empty(cap, np.int64); cols = np.empty(cap, np.int64); vals = np.empty(cap, np.complex128)
    nz = 0
    for c in range(n):
        a = RA[c]; b = RB[c]
        # diagonal
        d = legdiag(a, L, m, t, Farr, U, lam_like, lam_un, Uun_maxg) + legdiag(b, L, m, t, Farr, U, lam_like, lam_un, Uun_maxg)
        Ntot = popcount(a) + popcount(b)
        d -= mu * Ntot
        for x in range(L):
            if (a >> x) & 1:
                for y in range(L):
                    if (b >> y) & 1:
                        dd = (y - x) % L
                        if dd > L // 2:
                            dd -= L
                        D = (Ctab.shape[0] - 1) // 2
                        if -D <= dd <= D:
                            d += Ctab[dd + D]
        rows[nz] = c; cols[nz] = c; vals[nz] = d; nz += 1
        # off-diagonal: generate (a2,b2,amp)
        for leg in range(2):
            s = a if leg == 0 else b
            for j in range(L):
                if (s >> j) & 1:
                    for sgn in (1, -1):
                        k = (j + sgn * m) % L
                        if not ((s >> k) & 1):
                            s2 = s ^ (np.int64(1) << j) ^ (np.int64(1) << k)
                            if valid(s2, L, Farr):
                                res = j % m
                                amp = -t * np.exp(1j * sgn * phi[res] * m / L)
                                a2 = s2 if leg == 0 else a
                                b2 = b if leg == 0 else s2
                                ra, rb, kk, p = canon(a2, b2, L, m)
                                r = find(RA, RB, ra, rb)
                                if r >= 0:
                                    ph = np.exp(-2j * np.pi * kidx * kk / M)
                                    rows[nz] = r; cols[nz] = c
                                    vals[nz] = amp * ph * np.sqrt(per[c] / per[r]) ; nz += 1
        if tau != 0.0:
            for x in range(L):
                ia = (a >> x) & 1; ib = (b >> x) & 1
                if ia != ib:
                    a2 = a ^ (np.int64(1) << x); b2 = b ^ (np.int64(1) << x)
                    if valid(a2, L, Farr) and valid(b2, L, Farr):
                        ra, rb, kk, p = canon(a2, b2, L, m)
                        r = find(RA, RB, ra, rb)
                        if r >= 0:
                            ph = np.exp(-2j * np.pi * kidx * kk / M)
                            rows[nz] = r; cols[nz] = c
                            vals[nz] = tau * ph * np.sqrt(per[c] / per[r]); nz += 1
        if X != 0.0:
            for x in range(L):
                x1 = (x + 1) % L
                for o in range(2):
                    # o=0: A_x B_x1 -> B_x A_x1 ; o=1: reverse
                    p, q = (a, b) if o == 0 else (b, a)   # p holds the particle at x, q at x1
                    if ((p >> x) & 1) and ((q >> x1) & 1) and not ((q >> x) & 1) and not ((p >> x1) & 1):
                        p2 = p ^ (np.int64(1) << x) ^ (np.int64(1) << x1)
                        q2 = q ^ (np.int64(1) << x1) ^ (np.int64(1) << x)
                        if valid(p2, L, Farr) and valid(q2, L, Farr):
                            a2, b2 = (p2, q2) if o == 0 else (q2, p2)
                            ra, rb, kk, pp = canon(a2, b2, L, m)
                            r = find(RA, RB, ra, rb)
                            if r >= 0:
                                ph = np.exp(-2j * np.pi * kidx * kk / M)
                                rows[nz] = r; cols[nz] = c
                                vals[nz] = X * ph * np.sqrt(per[c] / per[r]); nz += 1
    return rows[:nz], cols[:nz], vals[:nz]


class Model:
    def __init__(self, m, L, kappa=None, tau=1.0, C=None, lam_like=0.0, lam_un=0.0, un_maxg=None, mu=0.0, U=None,
                 F=None, t=None, W=0.0, Vp=0.0, Vm=0.0, X=0.0, Cdir=None):
        """C: symmetric cross-leg contact table C[|y-x|]; Cdir: dict {y-x: value} (A at x, B at y), added to C;
        W, Vp, Vm, X: the mixing workstream's literal NN inter-leg couplings (W=C[0], Vp: y-x=+1, Vm: y-x=-1)."""
        p = params(m, kappa)
        self.m, self.L = m, L
        self.t = p['t'] if t is None else t
        self.F = p['F'] if F is None else F
        self.U = p['U'] if U is None else np.asarray(U, float)
        self.tau, self.mu = tau, mu
        D = 4 * m
        Ct = np.zeros(2 * D + 1)
        if C is not None:
            for d, v in enumerate(C):
                Ct[D + d] += v
                if d: Ct[D - d] += v
        for d, v in (Cdir or {}).items():
            Ct[D + d] += v
        Ct[D] += W; Ct[D + 1] += Vp; Ct[D - 1] += Vm
        self.C = Ct; self.X = X
        self.lam_like, self.lam_un = lam_like, lam_un
        self.un_maxg = 2 * m if un_maxg is None else un_maxg
        self._cache = {}

    def basis(self, cont, kidx=0):
        key = (tuple(cont), kidx)
        if key not in self._cache:
            st, A, B = build_basis(self.L, self.m, self.F, tuple(cont))
            keep, per = reps(A, B, self.L, self.m, kidx)
            self._cache[key] = (A[keep], B[keep], per[keep])
        return self._cache[key]

    def H(self, cont, kidx=0, phi=None):
        RA, RB, per = self.basis(cont, kidx)
        if len(RA) == 0:
            return None
        phi = np.zeros(self.m) if phi is None else np.asarray(phi, float)
        r, c, v = build_k(RA, RB, per, self.L, self.m, self.t, np.array(self.F, np.int64), self.U, self.tau,
                          self.C, self.lam_like, self.lam_un, self.un_maxg, self.mu, kidx, phi, self.X)
        n = len(RA)
        H = sparse.coo_matrix((v, (r, c)), shape=(n, n)).tocsr()
        if not np.any(phi) and (kidx == 0 or 2 * kidx == self.L // self.m):
            H = H.real
        return H

    def levels(self, cont, kidx=0, k=1, phi=None):
        H = self.H(cont, kidx, phi)
        if H is None:
            return np.array([])
        n = H.shape[0]
        if n <= 1500:
            return np.linalg.eigvalsh(H.toarray())[:k]
        return np.sort(eigsh(H, k=min(k, n - 2), which='SA', tol=1e-10)[0])


def compositions(N, m):
    import itertools
    for c in itertools.product(range(N + 1), repeat=m):
        if sum(c) == N:
            yield c


def cyc_reps(N, m):
    """compositions up to cyclic residue shift (translation by one rung) and reversal (reflection)."""
    seen = set(); out = []
    for c in compositions(N, m):
        variants = [tuple(c[i:] + c[:i]) for i in range(m)]
        rc = tuple(reversed(c))
        variants += [tuple(rc[i:] + rc[:i]) for i in range(m)]
        key = min(variants)
        if key not in seen:
            seen.add(key); out.append(key)
    return out
