"""Adversary's own T^3-momentum (k = 0) ED of the m = 3 two-leg residue ladder (leading order), restricted to
contents with no residue-0 particles, i.e. (0, n1, n2). Matrix-free-free: CSR built once by numba, Lanczos by
scipy eigsh. Definition of the model = ladders_r2/mixing/effmodel_contacts.py build() (checked in check_build.py).
Leg (q=3, t=128/3): blockade distances 1,2,4; hop j<->j+3 amplitude -t; diag -2t*#(pairs at distance 3)
 + 8*g8 + 2t*N (shift). Interleg: tau rung hop, W rung contact, Vp n_A(x)n_B(x+1), Vm n_B(x)n_A(x+1), X plaquette.
Species twist: forward hop j->j+3 of a residue-r particle gets exp(i*3*phi_r/L). Energies returned in units of t."""
import numpy as np, time, sys
from numba import njit, prange
from scipy.sparse.linalg import eigsh, LinearOperator
from legs import enum_legs

T = 128 / 3

@njit(cache=True)
def rot(s, k, L):
    k = k % L
    if k == 0: return s
    mask = (np.int64(1) << L) - 1
    return ((s << k) | (s >> (L - k))) & mask

@njit(cache=True)
def popc(x):
    c = 0
    while x:
        x &= x - 1; c += 1
    return c

@njit(cache=True)
def okadd(s, j, L):
    """can a particle be put at j in state s (s has no particle at j)?"""
    for r in (1, 2, 4):
        if (s >> ((j + r) % L)) & 1 or (s >> ((j - r) % L)) & 1: return False
    return True

@njit(cache=True)
def legdiag(s, L):
    e = 0.0; n = 0
    for j in range(L):
        if (s >> j) & 1:
            n += 1
            if (s >> ((j + 3) % L)) & 1: e -= 2 * T
            if (s >> ((j + 8) % L)) & 1 and not (s >> ((j + 3) % L)) & 1 and not (s >> ((j + 5) % L)) & 1: e += 8.0
    return e + 2 * T * n

@njit(cache=True)
def canon(a, b, L):
    """lexicographic min over T^3 translations; returns ra, rb, orbit size"""
    G = L // 3; ra = a; rb = b; per = G
    for q in range(1, G):
        x = rot(a, 3 * q, L); y = rot(b, 3 * q, L)
        if x == a and y == b and per == G: per = q
        if x < ra or (x == ra and y < rb): ra = x; rb = y
    return ra, rb, per

@njit(cache=True)
def amin(a, L):
    G = L // 3
    for q in range(1, G):
        if rot(a, 3 * q, L) < a: return False
    return True

@njit(parallel=True, cache=True)
def reps_for(As, Bs, L):
    n = As.shape[0]; cnt = np.zeros(n, np.int64)
    for i in prange(n):
        a = As[i]
        if not amin(a, L): continue
        c = 0
        for b in Bs:
            ra, rb, p = canon(a, b, L)
            if ra == a and rb == b: c += 1
        cnt[i] = c
    off = np.zeros(n + 1, np.int64); off[1:] = np.cumsum(cnt)
    RA = np.empty(off[-1], np.int64); RB = np.empty(off[-1], np.int64); PER = np.empty(off[-1], np.int64)
    for i in prange(n):
        if cnt[i] == 0: continue
        a = As[i]; k = off[i]
        for b in Bs:
            ra, rb, p = canon(a, b, L)
            if ra == a and rb == b:
                RA[k] = a; RB[k] = b; PER[k] = p; k += 1
    return RA, RB, PER

@njit(cache=True)
def find(RA, RB, a, b):
    lo = 0; hi = RA.shape[0]
    while lo < hi:
        mid = (lo + hi) // 2
        x = RA[mid]
        if x < a or (x == a and RB[mid] < b): lo = mid + 1
        else: hi = mid
    if lo < RA.shape[0] and RA[lo] == a and RB[lo] == b: return lo
    return -1

@njit(cache=True)
def moves(a, b, L, tau, X, oa, ob, amp, code):
    """off-diagonal moves from (a,b): fills arrays, returns count. code: +-r for forward/backward hop of residue r."""
    n = 0
    for leg in range(2):
        s = a if leg == 0 else b
        for j in range(L):
            if not (s >> j) & 1: continue
            for d in (3, -3):
                k = (j + d) % L
                if (s >> k) & 1: continue
                s0 = s ^ (np.int64(1) << j)
                if not okadd(s0, k, L): continue
                s1 = s0 | (np.int64(1) << k)
                if leg == 0: oa[n] = s1; ob[n] = b
                else: oa[n] = a; ob[n] = s1
                amp[n] = -T; code[n] = (j % 3) if d > 0 else -(j % 3); n += 1
    if tau != 0.0:
        for j in range(L):
            ja = (a >> j) & 1; jb = (b >> j) & 1
            if ja and not jb:
                a1 = a ^ (np.int64(1) << j)
                if okadd(b, j, L):
                    oa[n] = a1; ob[n] = b | (np.int64(1) << j); amp[n] = tau; code[n] = 0; n += 1
            elif jb and not ja:
                b1 = b ^ (np.int64(1) << j)
                if okadd(a, j, L):
                    oa[n] = a | (np.int64(1) << j); ob[n] = b1; amp[n] = tau; code[n] = 0; n += 1
    if X != 0.0:
        for j in range(L):
            k = (j + 1) % L
            m2 = (np.int64(1) << j) | (np.int64(1) << k)
            fwd = ((a >> j) & 1) and ((b >> k) & 1) and not ((b >> j) & 1) and not ((a >> k) & 1)
            bwd = ((b >> j) & 1) and ((a >> k) & 1) and not ((a >> j) & 1) and not ((b >> k) & 1)
            if fwd or bwd:
                a1 = a ^ m2; b1 = b ^ m2
                # validity: check each leg after the move
                ok = True
                for leg in range(2):
                    s1 = a1 if leg == 0 else b1
                    jj = k if ((s1 >> k) & 1) else j
                    if not okadd(s1 ^ (np.int64(1) << jj), jj, L): ok = False
                if ok:
                    oa[n] = a1; ob[n] = b1; amp[n] = X; code[n] = 0; n += 1
    return n

@njit(parallel=True, cache=True)
def build(RA, RB, PER, L, tau, W, Vp, Vm, X):
    D = RA.shape[0]
    cnt = np.zeros(D, np.int64); diag = np.zeros(D)
    for r in prange(D):
        oa = np.empty(8 * L, np.int64); ob = np.empty(8 * L, np.int64); amp = np.empty(8 * L); code = np.empty(8 * L, np.int8)
        a = RA[r]; b = RB[r]
        cnt[r] = moves(a, b, L, tau, X, oa, ob, amp, code)
        diag[r] = (legdiag(a, L) + legdiag(b, L) + W * popc(a & b) + Vp * popc(a & rot(b, -1, L))
                   + Vm * popc(b & rot(a, -1, L)))
    ptr = np.zeros(D + 1, np.int64); ptr[1:] = np.cumsum(cnt)
    col = np.empty(ptr[-1], np.int32); val = np.empty(ptr[-1]); cod = np.empty(ptr[-1], np.int8)
    for r in prange(D):
        oa = np.empty(8 * L, np.int64); ob = np.empty(8 * L, np.int64); amp = np.empty(8 * L); code = np.empty(8 * L, np.int8)
        n = moves(RA[r], RB[r], L, tau, X, oa, ob, amp, code)
        p = ptr[r]
        for i in range(n):
            ra, rb, pp = canon(oa[i], ob[i], L)
            c = find(RA, RB, ra, rb)
            col[p] = c; val[p] = amp[i] * np.sqrt(PER[r] / PER[c]); cod[p] = code[i]; p += 1
    return ptr, col, val, cod, diag

# stored: entry (r -> c) = <c|H|r>.  y[r] = sum_c conj(<c|H|r>) x[c]  (H hermitian)
@njit(parallel=True, cache=True)
def mv_real(ptr, col, val, diag, x):
    y = np.empty_like(x)
    for r in prange(x.shape[0]):
        s = diag[r] * x[r]
        for p in range(ptr[r], ptr[r + 1]): s += val[p] * x[col[p]]
        y[r] = s
    return y

@njit(parallel=True, cache=True)
def mv_cplx(ptr, col, val, cod, diag, ph, x):
    y = np.empty_like(x)
    for r in prange(x.shape[0]):
        s = diag[r] * x[r]
        for p in range(ptr[r], ptr[r + 1]):
            c = cod[p]
            f = val[p] * (ph[c] if c >= 0 else np.conj(ph[-c]))
            s += np.conj(f) * x[col[p]]
        y[r] = s
    return y

LEGS = {}
def sector(L, cont):
    n1, n2 = cont[1], cont[2]
    key = (L, n1 + n2)
    if key not in LEGS:
        st = enum_legs(L, (1, 2), n1 + n2)
        c1 = np.array([bin(int(s) & sum(1 << j for j in range(1, L, 3))).count('1') for s in st])
        c2 = np.array([bin(int(s) & sum(1 << j for j in range(2, L, 3))).count('1') for s in st])
        LEGS[key] = (st, c1, c2)
    st, c1, c2 = LEGS[key]
    RAs, RBs, Ps = [], [], []
    for a1 in range(n1 + 1):
        for a2 in range(n2 + 1):
            As = st[(c1 == a1) & (c2 == a2)]; Bs = st[(c1 == n1 - a1) & (c2 == n2 - a2)]
            if len(As) == 0 or len(Bs) == 0: continue
            ra, rb, p = reps_for(As, Bs, L)
            RAs.append(ra); RBs.append(rb); Ps.append(p)
    RA = np.concatenate(RAs); RB = np.concatenate(RBs); PER = np.concatenate(Ps)
    o = np.lexsort((RB, RA))
    return RA[o], RB[o], PER[o]

class Sector:
    def __init__(self, L, cont, V=-2.2, tau=1.0, W=10.0, X=-2.0):
        t0 = time.time()
        self.L = L; self.cont = cont
        self.RA, self.RB, self.PER = sector(L, cont)
        self.ptr, self.col, self.val, self.cod, self.diag = build(self.RA, self.RB, self.PER, L, tau * T, W * T,
                                                                  V * T, V * T, X * T)
        self.D = len(self.RA)
        self.tb = time.time() - t0
    def levels(self, nev=1, phi=(0.0, 0.0, 0.0), v0=None, tol=1e-10):
        D = self.D
        if not any(phi):
            op = LinearOperator((D, D), matvec=lambda x: mv_real(self.ptr, self.col, self.val, self.diag, x.ravel()),
                                dtype=np.float64)
        else:
            ph = np.exp(1j * 3 * np.array(phi, float) / self.L)
            op = LinearOperator((D, D), matvec=lambda x: mv_cplx(self.ptr, self.col, self.val, self.cod, self.diag, ph,
                                                                 x.ravel().astype(np.complex128)), dtype=np.complex128)
        if D < 3:
            import scipy.sparse as sp
            M = np.array([op.matvec(np.eye(D)[i]) for i in range(D)]).T
            return np.linalg.eigvalsh(M)[:nev] / T
        e, V = eigsh(op, k=min(nev, D - 2), which='SA', tol=tol, v0=v0,
                     ncv=(max(20, 2 * nev + 10) if D < 4_000_000 else 2 * nev + 14))
        o = np.argsort(e); self.vec = V[:, o[0]]
        return e[o] / T

if __name__ == '__main__':
    L = int(sys.argv[1]); cont = tuple(int(c) for c in sys.argv[2])
    S = Sector(L, cont)
    print('dim', S.D, 'nnz', len(S.col), 'build %.1fs' % S.tb)
    t0 = time.time(); print(S.levels(4), '%.1fs' % (time.time() - t0))
