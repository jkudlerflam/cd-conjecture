"""Generic translation-invariant ring ED in (charge, momentum) sectors.

Spin (tensor-product) language throughout: a ring of J sites ("cells"), local
dimension d, state encoded as a base-d integer s = sum_m digit_m d^m.
A Hamiltonian is a list of local terms (r, h) with h a dense d^r x d^r matrix
acting on sites i..i+r-1 (mod J), local index a = sum_{m<r} digit_{i+m} d^m;
H = sum_i sum_terms h placed at i.  Every term must conserve the additive
charge q[digit].

Provenance: toy_numerics workstream, Claude Opus 5.5 subagent, 2026-12-11.
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh, lobpcg


def sector_states(J, d, q, Q):
    """All base-d integers of J digits with total charge Q (sorted int64)."""
    q = np.asarray(q)
    h1 = J // 2
    h2 = J - h1

    def half(n):
        vals = np.arange(d ** n, dtype=np.int64)
        ch = np.zeros(d ** n, dtype=np.int64)
        x = vals.copy()
        for _ in range(n):
            ch += q[x % d]
            x //= d
        return vals, ch

    lo, clo = half(h1)
    hi, chi = half(h2)
    out = []
    for c in np.unique(clo):
        a = lo[clo == c]
        b = hi[chi == Q - c]
        if len(b) == 0:
            continue
        out.append((b[:, None] * d ** h1 + a[None, :]).ravel())
    if not out:
        return np.zeros(0, dtype=np.int64)
    s = np.concatenate(out)
    s.sort()
    return s


def rotate(s, J, d):
    """Translation T: digit at site m moves to site m+1 (mod J)."""
    top = d ** (J - 1)
    return (s % top) * d + s // top


def find_reps(s, J, d):
    """Return (rep, shift j*, period R) with rep = T^{j*} s minimal."""
    rep = s.copy()
    jstar = np.zeros(len(s), dtype=np.int64)
    R = np.full(len(s), J, dtype=np.int64)
    x = s.copy()
    for j in range(1, J):
        x = rotate(x, J, d)
        m = x < rep
        rep[m] = x[m]
        jstar[m] = j
        back = (x == s) & (R == J)
        R[back] = j
    return rep, jstar, R


class Sector:
    def __init__(self, J, d, q, Q, kidx):
        self.J, self.d, self.kidx = J, d, kidx
        allst = sector_states(J, d, q, Q)
        reps = []
        Rs = []
        chunk = 4_000_000
        for c0 in range(0, len(allst), chunk):
            s = allst[c0:c0 + chunk]
            rep, _, R = find_reps(s, J, d)
            m = rep == s
            reps.append(s[m])
            Rs.append(R[m])
        reps = np.concatenate(reps) if reps else np.zeros(0, np.int64)
        R = np.concatenate(Rs) if Rs else np.zeros(0, np.int64)
        ok = (kidx * R) % J == 0
        self.reps = reps[ok]
        self.R = R[ok]
        self.k = 2 * np.pi * kidx / J
        self.dim = len(self.reps)
        self.real = (2 * kidx) % J == 0


def build_H(sec, terms, dtype=None):
    J, d = sec.J, sec.d
    reps = sec.reps
    if sec.dim == 0:
        return None
    pw = d ** np.arange(J, dtype=np.int64)
    rows, cols, vals = [], [], []
    src_idx = np.arange(sec.dim)
    for (r, h) in terms:
        h = np.asarray(h)
        B, A = np.nonzero(np.abs(h) > 1e-15)
        if len(A) == 0:
            continue
        # digits of local indices
        dA = np.array([(A // d ** m) % d for m in range(r)])  # r x nnz
        dB = np.array([(B // d ** m) % d for m in range(r)])
        hv = h[B, A]
        for i in range(J):
            sites = [(i + m) % J for m in range(r)]
            loc = np.zeros(sec.dim, dtype=np.int64)
            for m, st in enumerate(sites):
                loc += ((reps // pw[st]) % d) * d ** m
            delta = np.zeros(len(A), dtype=np.int64)
            for m, st in enumerate(sites):
                delta += (dB[m] - dA[m]) * pw[st]
            order = np.argsort(loc, kind='stable')
            sl = loc[order]
            for a in np.unique(A):
                lo_, hi_ = np.searchsorted(sl, [a, a + 1])
                if lo_ == hi_:
                    continue
                idx = order[lo_:hi_]
                for e in np.nonzero(A == a)[0]:
                    rows.append(idx)
                    cols.append(reps[idx] + delta[e])  # new state (temp)
                    vals.append(np.full(len(idx), hv[e]))
    src = np.concatenate(rows)
    new = np.concatenate(cols)
    amp = np.concatenate(vals).astype(complex)
    rep, jstar, R = find_reps(new, J, d)
    pos = np.searchsorted(reps, rep)
    pos = np.minimum(pos, sec.dim - 1)
    found = reps[pos] == rep
    src, pos, amp, jstar = src[found], pos[found], amp[found], jstar[found]
    k = sec.k
    amp = amp * np.exp(-1j * k * jstar) * np.sqrt(sec.R[src] / sec.R[pos])
    if sec.real:
        amp = amp.real
    M = sp.coo_matrix((amp, (pos, src)), shape=(sec.dim, sec.dim)).tocsr()
    M.sum_duplicates()
    return M


def lowest(sec, terms, nev=4, tol=1e-12):
    H = build_H(sec, terms)
    if H is None:
        return np.array([])
    n = H.shape[0]
    if n <= 400:
        Hd = H.toarray()
        Hd = 0.5 * (Hd + Hd.conj().T)
        return np.linalg.eigvalsh(Hd)[:nev]
    nev = min(nev, n - 2)
    # small nev is essential: near-degenerate pairs make Lanczos slow
    w = eigsh(H, k=nev, which='SA', tol=tol, return_eigenvectors=False, ncv=40, maxiter=100000)
    return np.sort(w)


def spectrum_sectors(J, d, q, Q, terms, kidxs, nev=4):
    out = {}
    for kk in kidxs:
        sec = Sector(J, d, q, Q, kk % J)
        out[kk % J] = lowest(sec, terms, nev=nev).tolist()
    return out


def ground_vec(sec, terms, tol=1e-11):
    H = build_H(sec, terms)
    w, v = eigsh(H, k=1, which='SA', tol=tol, ncv=40, maxiter=100000)
    return w[0], v[:, 0]


def digit_count(sec, digit):
    """Number of sites carrying a given local state, for each representative."""
    s = sec.reps.copy()
    cnt = np.zeros(sec.dim, dtype=np.int64)
    for _ in range(sec.J):
        cnt += (s % sec.d) == digit
        s //= sec.d
    return cnt
