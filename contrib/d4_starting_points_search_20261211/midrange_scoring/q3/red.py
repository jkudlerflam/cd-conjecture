"""Ring ED of the q=3 (m=3) s=1 word model, composition x T^3 momentum k=0 sector, with species twists.
Same model as qubit_midrange_labels allmix/amodel.py (q=3, dV = (-2t,-2t,-8) on gaps 5,7,8), reimplemented in numba
for L <= 63 (64-bit masks).  Units: energies / t, t = 128/3, couplings J (XL), Js (XS) in units of t.
H = 2tN + sum_gaps V(g) - t sum hops(+-3) - J t XL - Js t XS ;  V3 = V5 = V7 = -2t, all other V = 0 (V8 = 8 - 8 = 0).
Off-diagonal elements are all <= 0 (stoquastic), so each composition's ground state lies at T^3 momentum 0.
Twist: each move multiplies by exp(i sum_a phi_a D_a / L), D_a = displacement of the residue-a occupant (matched by
residue; unique since moved pairs have unlike residues).  phi_a = 2pi is a gauge transformation (flux per species).
Mask convention: particle at x <-> bit (L-1-x); canonical rep = max over T^3 rotations (lowest particle in {0,1,2})."""
import numpy as np, numba as nb, time
from scipy import sparse
from scipy.sparse.linalg import eigsh

T = 128 / 3
# (g, d1, d2, family) for a consecutive pair {x, x+g} -> {x+d1, x+g+d2}; family 1 = XL, 2 = XS
MOVES = np.array([(5, 2, 4, 1), (7, -2, -4, 1), (5, -4, -2, 1), (7, 4, 2, 1), (5, -1, 1, 2), (7, 1, -1, 2)], np.int64)

@nb.njit(cache=True)
def rot(s, k, L, full):
    k %= L
    if k == 0: return s
    return ((s << np.uint64(k)) | (s >> np.uint64(L - k))) & full

@nb.njit(cache=True)
def bit(x, L):
    return np.uint64(1) << np.uint64(L - 1 - x)

@nb.njit(cache=True)
def canon(s, L, full):
    best = s; P = L // 3
    for k in range(1, P):
        r = rot(s, 3 * k, L, full)
        if r > best: best = r
    return best

@nb.njit(cache=True)
def period(s, L, full):
    P = L // 3
    for k in range(1, P + 1):
        if rot(s, 3 * k, L, full) == s: return k
    return P

@nb.njit(cache=True)
def valid(s, L, full, N):
    c = 0; u = s
    while u:
        u &= u - np.uint64(1); c += 1
    if c != N: return False
    for d in (1, 2, 4):
        if s & rot(s, d, L, full): return False
    return True

@nb.njit(cache=True)
def enum(L, c0, c1, c2):
    """all canonical reps of composition (c0,c1,c2): DFS over positions, lowest particle x0 in {0,1,2}."""
    N = c0 + c1 + c2; full = (np.uint64(1) << np.uint64(L)) - np.uint64(1) if L < 64 else np.uint64(0xFFFFFFFFFFFFFFFF)
    out = np.empty(1 << 20, np.uint64); n = 0
    tgt = np.array([c0, c1, c2]); cnt = np.zeros(3, np.int64)
    xs = np.zeros(N + 1, np.int64)
    for x0 in range(3):
        if tgt[x0 % 3] == 0: continue
        # iterative DFS: xs[0]=x0, next candidate pointer
        xs[0] = x0; cnt[:] = 0; cnt[x0 % 3] = 1
        nxt = np.zeros(N + 1, np.int64); depth = 1; nxt[1] = x0 + 3
        while depth >= 1:
            if depth == N:
                g = L - xs[N - 1] + xs[0]
                if g >= 3 and g != 4:
                    s = np.uint64(0)
                    for i in range(N): s |= bit(xs[i], L)
                    if canon(s, L, full) == s:
                        if n >= out.shape[0]:
                            o2 = np.empty(out.shape[0] * 2, np.uint64); o2[:n] = out[:n]; out = o2
                        out[n] = s; n += 1
                depth -= 1
                cnt[xs[depth] % 3] -= 1
                continue
            j = nxt[depth]
            placed = False
            while j < L:
                gap = j - xs[depth - 1]
                if gap != 4 and gap >= 3 and cnt[j % 3] < tgt[j % 3] and (N - depth - 1) * 3 <= L - j - 3 + xs[0] + 0 * L:
                    if L - j + xs[0] >= 3:
                        placed = True; break
                j += 1
            if not placed:
                depth -= 1
                if depth >= 1: cnt[xs[depth] % 3] -= 1
                continue
            xs[depth] = j; cnt[j % 3] += 1; nxt[depth] = j + 1
            depth += 1
            if depth < N: nxt[depth] = j + 3
            if depth == N: pass
        # loop ends when depth==0
    return out[:n]

@nb.njit(cache=True)
def build(L, N, reps):
    full = (np.uint64(1) << np.uint64(L)) - np.uint64(1)
    n = reps.shape[0]; cap = n * (2 * N + 3 * N) + 16
    R = np.empty(cap, np.int64); C = np.empty(cap, np.int64); A = np.empty(cap, np.float64)
    F = np.empty(cap, np.int8); D = np.zeros((cap, 3), np.int8)
    ncont = np.zeros(n, np.int64); per = np.empty(n, np.int64)
    for a in range(n): per[a] = period(reps[a], L, full)
    m = 0; xs = np.empty(N, np.int64)
    for a in range(n):
        s = reps[a]; k = 0
        for x in range(L):
            if s & bit(x, L):
                xs[k] = x; k += 1
        for i in range(N):
            g = (xs[(i + 1) % N] - xs[i]) % L
            if g == 0: g = L
            if g == 3 or g == 5 or g == 7: ncont[a] += 1
        for i in range(N):
            x = xs[i]
            # hops
            for d in (3, -3):
                y = (x + d) % L
                t2 = (s & ~bit(x, L)) | bit(y, L)
                if valid(t2, L, full, N):
                    c = canon(t2, L, full); b = np.searchsorted(reps, c)
                    if b < n and reps[b] == c:
                        R[m] = b; C[m] = a; F[m] = 0; A[m] = -np.sqrt(per[a] / per[b])
                        D[m, 0] = 0; D[m, 1] = 0; D[m, 2] = 0; D[m, x % 3] = d; m += 1
            # pair moves with x as left member
            for q in range(MOVES.shape[0]):
                g = MOVES[q, 0]; d1 = MOVES[q, 1]; d2 = MOVES[q, 2]
                y = (x + g) % L
                if not (s & bit(y, L)): continue
                t2 = (s & ~bit(x, L) & ~bit(y, L)) | bit((x + d1) % L, L) | bit((y + d2) % L, L)
                if valid(t2, L, full, N):
                    c = canon(t2, L, full); b = np.searchsorted(reps, c)
                    if b < n and reps[b] == c:
                        R[m] = b; C[m] = a; F[m] = MOVES[q, 3]; A[m] = -np.sqrt(per[a] / per[b])
                        D[m, 0] = 0; D[m, 1] = 0; D[m, 2] = 0
                        D[m, x % 3] = g + d2; D[m, y % 3] = d1 - g; m += 1
    return R[:m], C[:m], A[:m], F[:m], D[:m], ncont

class Sector:
    def __init__(self, L, compo):
        self.L, self.compo, self.N = L, tuple(compo), sum(compo)
        t0 = time.time()
        reps = enum(L, *compo); reps.sort(); self.reps = reps; self.n = len(reps)
        if self.n:
            self.R, self.C, self.A, self.F, self.D, nc = build(L, self.N, reps)
            self.diag = 2.0 * (self.N - nc)
            if self.N == 1: self.diag = np.full(self.n, 2.0)
        self.tb = time.time() - t0

    def H(self, J, Js=None, phi=(0., 0., 0.)):
        Js = J if Js is None else Js
        coup = np.array([1.0, J, Js])[self.F]
        v = self.A * coup
        ph = np.asarray(phi, float)
        if np.any(ph != 0):
            v = v * np.exp(1j * (self.D.astype(float) @ ph) / self.L)
        M = sparse.coo_matrix((v, (self.R, self.C)), shape=(self.n, self.n)).tocsr()
        return M + sparse.diags(self.diag)

    def levels(self, J, Js=None, phi=(0., 0., 0.), k=2, v0=None):
        if self.n == 0: return np.array([np.inf]), None
        H = self.H(J, Js, phi)
        if self.n <= 1500:
            w, v = np.linalg.eigh(H.toarray()); return w[:k], v[:, 0]
        w, v = eigsh(H, k=k, which='SA', tol=1e-10, v0=v0, ncv=max(20, 2 * k + 1))
        o = np.argsort(w); return w[o], v[:, o[0]]

def partitions(N):
    return [(a, b, N - a - b) for a in range(N, -1, -1) for b in range(min(a, N - a), -1, -1) if N - a - b <= b]
