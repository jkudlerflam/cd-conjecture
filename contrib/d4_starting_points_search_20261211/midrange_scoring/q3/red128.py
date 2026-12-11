"""Ring ED for L <= 128 (two-word keys), same model and conventions as red.py, parallel numba build and matvec.
States are canonical position lists (lexicographically smallest rotation by 3k); key = bitmask with bit (L-1-x)
split in (hi, lo).  Columns of H (moves out of each rep) are stored CSC-like; H is symmetric (k=0, real) or
Hermitian (twisted), so y_a = sum_{entries of column a} conj(v) x_b."""
import numpy as np, numba as nb, time
from numba import prange
from scipy.sparse.linalg import eigsh, LinearOperator

MOVES = np.array([(5, 2, 4, 1), (7, -2, -4, 1), (5, -4, -2, 1), (7, 4, 2, 1), (5, -1, 1, 2), (7, 1, -1, 2)], np.int64)

@nb.njit(cache=True)
def canon(xs, N, L, out):
    """out <- canonical sorted positions; returns number of rotations giving it (stabiliser size)."""
    r0 = 3
    for i in range(N):
        if xs[i] % 3 < r0: r0 = xs[i] % 3
    have = False; cnt = 0
    for i in range(N):
        if xs[i] % 3 != r0: continue
        sh = xs[i] - r0
        if not have:
            for j in range(N): out[j] = (xs[(i + j) % N] - sh) % L
            have = True; cnt = 1; continue
        cmp = 0
        for j in range(N):
            v = (xs[(i + j) % N] - sh) % L
            if v < out[j]: cmp = -1; break
            if v > out[j]: cmp = 1; break
        if cmp == -1:
            for j in range(N): out[j] = (xs[(i + j) % N] - sh) % L
            cnt = 1
        elif cmp == 0:
            cnt += 1
    return cnt

@nb.njit(cache=True)
def key(xs, N, L):
    hi = np.uint64(0); lo = np.uint64(0)
    for j in range(N):
        b = L - 1 - xs[j]
        if b >= 64: hi |= np.uint64(1) << np.uint64(b - 64)
        else: lo |= np.uint64(1) << np.uint64(b)
    return hi, lo

@nb.njit(cache=True)
def decode(hi, lo, L, xs):
    k = 0
    for x in range(L):
        b = L - 1 - x
        if b >= 64: v = (hi >> np.uint64(b - 64)) & np.uint64(1)
        else: v = (lo >> np.uint64(b)) & np.uint64(1)
        if v: xs[k] = x; k += 1
    return k

@nb.njit(cache=True)
def okgaps(xs, N, L):
    for j in range(N):
        g = xs[(j + 1) % N] - xs[j] if j < N - 1 else L - xs[N - 1] + xs[0]
        if g < 3 or g == 4: return False
    return True

@nb.njit(cache=True)
def dfs_prefix(L, tgt, x0, x1, write, outhi, outlo, off):
    N = tgt[0] + tgt[1] + tgt[2]
    cnt = np.zeros(3, np.int64); xs = np.zeros(N, np.int64); cx = np.zeros(N, np.int64)
    xs[0] = x0; xs[1] = x1; cnt[x0 % 3] += 1; cnt[x1 % 3] += 1
    if cnt[x0 % 3] > tgt[x0 % 3] or cnt[x1 % 3] > tgt[x1 % 3]: return 0
    n = 0
    if N == 2:
        if okgaps(xs, N, L):
            c = canon(xs, N, L, cx); same = True
            for j in range(N):
                if cx[j] != xs[j]: same = False
            if same:
                if write:
                    h, l = key(xs, N, L); outhi[off + n] = h; outlo[off + n] = l
                n += 1
        return n
    nxt = np.zeros(N + 1, np.int64); depth = 2; nxt[2] = x1 + 3
    while depth >= 2:
        if depth == N:
            g = L - xs[N - 1] + xs[0]
            if g >= 3 and g != 4:
                canon(xs, N, L, cx); same = True
                for j in range(N):
                    if cx[j] != xs[j]: same = False; break
                if same:
                    if write:
                        h, l = key(xs, N, L); outhi[off + n] = h; outlo[off + n] = l
                    n += 1
            depth -= 1
            cnt[xs[depth] % 3] -= 1
            continue
        j = nxt[depth]; placed = False
        while j < L:
            gap = j - xs[depth - 1]
            if gap >= 3 and gap != 4 and cnt[j % 3] < tgt[j % 3] and (N - depth - 1) * 3 <= L - j - 3 + xs[0] and L - j + xs[0] >= 3:
                placed = True; break
            j += 1
        if not placed:
            depth -= 1
            if depth >= 2: cnt[xs[depth] % 3] -= 1
            continue
        xs[depth] = j; cnt[j % 3] += 1; nxt[depth] = j + 1
        depth += 1
        if depth < N: nxt[depth] = j + 3
    return n

@nb.njit(parallel=True, cache=True)
def enum(L, tgt):
    pref = []
    for x0 in range(3):
        for x1 in range(x0 + 3, L):
            if (x1 - x0) != 4: pref.append((x0, x1))
    P = len(pref); counts = np.zeros(P, np.int64)
    dummy = np.zeros(1, np.uint64)
    for p in prange(P):
        counts[p] = dfs_prefix(L, tgt, pref[p][0], pref[p][1], False, dummy, dummy, 0)
    offs = np.zeros(P + 1, np.int64)
    for p in range(P): offs[p + 1] = offs[p] + counts[p]
    hi = np.empty(offs[P], np.uint64); lo = np.empty(offs[P], np.uint64)
    for p in prange(P):
        if counts[p]: dfs_prefix(L, tgt, pref[p][0], pref[p][1], True, hi, lo, offs[p])
    return hi, lo

@nb.njit(cache=True)
def find(hi, lo, h, l):
    a = 0; b = hi.shape[0]
    while a < b:
        m = (a + b) >> 1
        if hi[m] < h or (hi[m] == h and lo[m] < l): a = m + 1
        else: b = m
    if a < hi.shape[0] and hi[a] == h and lo[a] == l: return a
    return -1

@nb.njit(cache=True)
def col(a, hi, lo, L, N, write, R, F, D, AMP, off, per):
    xs = np.zeros(N, np.int64); ys = np.zeros(N, np.int64); cx = np.zeros(N, np.int64)
    decode(hi[a], lo[a], L, xs); m = 0; P = L // 3
    for i in range(N):
        x = xs[i]
        for d in (3, -3):
            for j in range(N): ys[j] = xs[j]
            ys[i] = (x + d) % L
            ys.sort()
            if okgaps(ys, N, L):
                s = canon(ys, N, L, cx); h, l = key(cx, N, L); b = find(hi, lo, h, l)
                if b >= 0:
                    if write:
                        R[off + m] = b; F[off + m] = 0; D[off + m, 0] = 0; D[off + m, 1] = 0; D[off + m, 2] = 0
                        D[off + m, x % 3] = d; AMP[off + m] = -np.sqrt(per[a] / per[b])
                    m += 1
        y = xs[(i + 1) % N]; g = (y - x) % L
        if N < 2: continue
        for q in range(MOVES.shape[0]):
            if MOVES[q, 0] != g: continue
            d1 = MOVES[q, 1]; d2 = MOVES[q, 2]
            for j in range(N): ys[j] = xs[j]
            ys[i] = (x + d1) % L; ys[(i + 1) % N] = (y + d2) % L
            ys.sort()
            if okgaps(ys, N, L):
                s = canon(ys, N, L, cx); h, l = key(cx, N, L); b = find(hi, lo, h, l)
                if b >= 0:
                    if write:
                        R[off + m] = b; F[off + m] = MOVES[q, 3]; D[off + m, 0] = 0; D[off + m, 1] = 0; D[off + m, 2] = 0
                        D[off + m, x % 3] = g + d2; D[off + m, y % 3] = d1 - g; AMP[off + m] = -np.sqrt(per[a] / per[b])
                    m += 1
    return m

@nb.njit(parallel=True, cache=True)
def build(hi, lo, L, N):
    n = hi.shape[0]; per = np.empty(n); ncont = np.zeros(n, np.int64); P = L // 3
    for a in prange(n):
        xs = np.zeros(N, np.int64); cx = np.zeros(N, np.int64)
        decode(hi[a], lo[a], L, xs); per[a] = P / canon(xs, N, L, cx)
        for j in range(N):
            g = xs[j + 1] - xs[j] if j < N - 1 else L - xs[N - 1] + xs[0]
            if g == 3 or g == 5 or g == 7: ncont[a] += 1
    cnt = np.zeros(n + 1, np.int64)
    dR = np.zeros(1, np.int32); dF = np.zeros(1, np.int8); dD = np.zeros((1, 3), np.int8); dA = np.zeros(1)
    for a in prange(n): cnt[a + 1] = col(a, hi, lo, L, N, False, dR, dF, dD, dA, 0, per)
    ptr = np.cumsum(cnt)
    R = np.empty(ptr[n], np.int32); F = np.empty(ptr[n], np.int8); D = np.empty((ptr[n], 3), np.int8); A = np.empty(ptr[n])
    for a in prange(n): col(a, hi, lo, L, N, True, R, F, D, A, ptr[a], per)
    return ptr, R, F, D, A, ncont

@nb.njit(parallel=True, cache=True)
def mv_real(ptr, R, V, diag, x, y):
    for a in prange(diag.shape[0]):
        s = diag[a] * x[a]
        for e in range(ptr[a], ptr[a + 1]): s += V[e] * x[R[e]]
        y[a] = s

@nb.njit(parallel=True, cache=True)
def mv_cplx(ptr, R, V, diag, x, y):
    for a in prange(diag.shape[0]):
        s = diag[a] * x[a]
        for e in range(ptr[a], ptr[a + 1]): s += np.conj(V[e]) * x[R[e]]
        y[a] = s

class Sector:
    def __init__(self, L, compo, verbose=False):
        self.L, self.compo, self.N = L, tuple(compo), sum(compo)
        t0 = time.time()
        hi, lo = enum(L, np.array(compo, np.int64))
        o = np.lexsort((lo, hi)); self.hi, self.lo = hi[o], lo[o]; self.n = len(o)
        if verbose: print('enum', self.n, round(time.time() - t0, 1), flush=True)
        self.ptr, self.R, self.F, self.D, self.A, nc = build(self.hi, self.lo, L, self.N)
        self.diag = 2.0 * (self.N - nc) if self.N > 1 else np.full(self.n, 2.0)
        self.tb = time.time() - t0
        if verbose: print('built nnz', len(self.R), round(self.tb, 1), flush=True)

    def vals(self, J, Js=None, phi=(0., 0., 0.)):
        Js = J if Js is None else Js
        v = self.A * np.array([1.0, J, Js])[self.F]
        ph = np.asarray(phi, float)
        if np.any(ph != 0):
            v = v * np.exp(1j * (self.D.astype(float) @ ph) / self.L)
        return v

    def levels(self, J, Js=None, phi=(0., 0., 0.), k=2, v0=None, tol=1e-10):
        if self.n == 0: return np.array([np.inf]), None
        V = self.vals(J, Js, phi); cplx = np.iscomplexobj(V)
        dt = complex if cplx else float
        f = mv_cplx if cplx else mv_real
        def mv(x):
            x = np.ascontiguousarray(x.ravel(), dtype=dt); y = np.empty_like(x); f(self.ptr, self.R, V, self.diag, x, y); return y
        if self.n <= 1500:
            Hd = np.zeros((self.n, self.n), dt); I = np.eye(self.n, dtype=dt)
            for j in range(self.n): Hd[:, j] = mv(I[:, j])
            w, v = np.linalg.eigh(Hd); return w[:k], v[:, 0]
        op = LinearOperator((self.n, self.n), matvec=mv, dtype=dt)
        w, v = eigsh(op, k=k, which='SA', tol=tol, v0=v0, ncv=max(20, 2 * k + 1))
        o = np.argsort(w); return w[o], v[:, o[0]]
