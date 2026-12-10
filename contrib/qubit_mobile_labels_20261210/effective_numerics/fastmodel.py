"""numba version of model.py (same Hamiltonian, same conventions; validated in tests_fast.py).
States are int64 bitmasks (L<=62)."""
import numpy as np, numba as nb
from scipy import sparse
from scipy.sparse.linalg import eigsh

TT = {4: 1.0, 3: 128 / 3}


@nb.njit(cache=True)
def gap_ok(g, m):
    if m == 4:
        return g >= 4
    return g >= 3 and g != 4


@nb.njit(cache=True)
def gen_states(L, m, N):
    cap = 1 << 22
    out = np.empty(cap, np.int64); n = 0
    pos = np.zeros(N, np.int64)
    for x0 in range(L):
        pos[0] = x0
        depth = 1
        pos[1 % N] = x0  # candidate cursor
        cur = np.zeros(N + 1, np.int64)
        cur[1] = x0  # last tried position for slot 1
        if N == 1:
            out[n] = 1 << x0; n += 1; continue
        while depth >= 1:
            # try next position for slot depth
            nxt = cur[depth] + 1
            placed = False
            while nxt < L:
                if gap_ok(nxt - pos[depth - 1], m):
                    placed = True; break
                nxt += 1
            if not placed:
                depth -= 1
                continue
            cur[depth] = nxt; pos[depth] = nxt
            if depth == N - 1:
                if gap_ok(L - pos[N - 1] + pos[0], m):
                    s = 0
                    for i in range(N):
                        s |= 1 << pos[i]
                    if n >= out.size:
                        out2 = np.empty(out.size * 2, np.int64); out2[:n] = out[:n]; out = out2
                    out[n] = s; n += 1
            else:
                depth += 1
                cur[depth] = pos[depth - 1]
    return out[:n]


@nb.njit(cache=True)
def rot(s, sh, L):
    sh = sh % L
    if sh == 0:
        return s
    mask = (np.int64(1) << L) - 1
    return ((s << sh) | (s >> (L - sh))) & mask


@nb.njit(cache=True)
def rep_info(s, L, step):
    P = L // step
    best = s; l = 0; R = P; c = s
    for r in range(1, P + 1):
        c = rot(c, step, L)
        if c == s:
            R = r; break
        if c < best:
            best = c; l = r
    return best, l, R


@nb.njit(cache=True)
def table(states, L, m, step):
    n = states.size
    isrep = np.zeros(n, np.bool_); per = np.zeros(n, np.int64); comp = np.zeros((n, m), np.int64)
    for i in range(n):
        s = states[i]
        b, l, R = rep_info(s, L, step)
        if b == s:
            isrep[i] = True; per[i] = R
            for j in range(L):
                if (s >> j) & 1:
                    comp[i, j % m] += 1
    return isrep, per, comp


@nb.njit(cache=True)
def diag(s, L, m, lam, kap, t):
    xs = np.empty(64, np.int64); N = 0
    for j in range(L):
        if (s >> j) & 1:
            xs[N] = j; N += 1
    e = 2 * t * N
    if N < 2:
        return e
    for i in range(N):
        g = (xs[(i + 1) % N] - xs[i]) % L
        if m == 4:
            if g == 4: e += -2 * lam
            elif g == 5: e += kap * 10 / 3
            elif g == 6: e += kap * 14 / 3
        else:
            if g == 3: e += -2 * t * lam
            elif g == 8: e += kap * 8.0
    return e


@nb.njit(cache=True)
def build(reps, per, L, m, step, k, J, taur, taui, lam, kap, R, t):
    n = reps.size
    xs = np.empty(64, np.int64)
    cap = n * 64 + 16
    rows = np.empty(cap, np.int64); cols = np.empty(cap, np.int64); vals = np.empty(cap, np.complex128)
    c = 0
    tau = taur + 1j * taui
    for a in range(n):
        s = reps[a]
        rows[c] = a; cols[c] = a; vals[c] = diag(s, L, m, lam, kap, t); c += 1
        N = 0
        for j in range(L):
            if (s >> j) & 1:
                xs[N] = j; N += 1
        # list of candidate targets
        for i in range(N):
            x = xs[i]
            for q in range(4):
                if q == 0: d = m; amp = -t + 0j
                elif q == 1: d = -m; amp = -t + 0j
                elif q == 2: d = 1; amp = tau
                else: d = -1; amp = np.conj(tau)
                if amp == 0:
                    continue
                y = (x + d) % L
                if (s >> y) & 1:
                    continue
                ns = (s ^ (np.int64(1) << x)) | (np.int64(1) << y)
                rb, l, Rb = rep_info(ns, L, step)
                b = np.searchsorted(reps, rb)
                if b < n and reps[b] == rb:
                    rows[c] = b; cols[c] = a
                    vals[c] = amp * np.exp(1j * k * l) * np.sqrt(per[a] / per[b]); c += 1
        if J != 0.0 and N >= 2:
            for i in range(N):
                x = xs[i]; y = xs[(i + 1) % N]
                g = (y - x) % L
                r = g % m
                if r == 0 or g > R:
                    continue
                for q in range(2):
                    d = r if q == 0 else r - m
                    if g - 2 * d <= 0:
                        continue
                    nx = (x + d) % L; ny = (y - d) % L
                    base = s ^ (np.int64(1) << x) ^ (np.int64(1) << y)
                    if (base >> nx) & 1 or (base >> ny) & 1 or nx == ny:
                        continue
                    ns = base | (np.int64(1) << nx) | (np.int64(1) << ny)
                    rb, l, Rb = rep_info(ns, L, step)
                    b = np.searchsorted(reps, rb)
                    if b < n and reps[b] == rb:
                        rows[c] = b; cols[c] = a
                        vals[c] = -J * np.exp(1j * k * l) * np.sqrt(per[a] / per[b]); c += 1
    return rows[:c], cols[:c], vals[:c]


class Model:
    def __init__(self, L, m, N, step):
        self.L, self.m, self.N, self.step, self.t = L, m, N, step, TT[m]
        st = gen_states(L, m, N)
        isrep, per, comp = table(st, L, m, step)
        self.reps = st[isrep]; self.per = per[isrep]; self.comp = comp[isrep]
        o = np.argsort(self.reps); self.reps, self.per, self.comp = self.reps[o], self.per[o], self.comp[o]
        self.nstates = st.size

    def compositions(self):
        return sorted(set(map(tuple, self.comp)))

    def sector(self, kidx, compo=None):
        P = self.L // self.step
        sel = (kidx * self.per) % P == 0
        if compo is not None:
            sel &= np.all(self.comp == np.array(compo), axis=1)
        return self.reps[sel], self.per[sel]

    def H(self, kidx, compo=None, J=0.0, tau=0.0, lam=1.0, kap=1.0, R=None):
        reps, per = self.sector(kidx, compo)
        k = 2 * np.pi * kidx / (self.L // self.step)
        R = 3 * self.m if R is None else R
        r, c, v = build(reps, per, self.L, self.m, self.step, k, J, complex(tau).real, complex(tau).imag,
                        lam, kap, R, self.t)
        n = reps.size
        return sparse.coo_matrix((v, (r, c)), shape=(n, n)).tocsr(), reps, per


def lowest(H, k=4, vecs=False):
    n = H.shape[0]
    if n == 0:
        return (np.array([]), None) if vecs else np.array([])
    if n <= 700:
        e, v = np.linalg.eigh(H.toarray())
        return (e[:k], v[:, :k]) if vecs else e[:k]
    e, v = eigsh(H, k=min(k, n - 2), which='SA', tol=1e-11)
    o = np.argsort(e)
    return (e[o], v[:, o]) if vecs else e[o]
