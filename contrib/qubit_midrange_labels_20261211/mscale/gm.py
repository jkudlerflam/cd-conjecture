"""Generic-m equal-contact word model (phenomenological for m >= 5).
N hard-core particles on a ring of L sites (m | L); consecutive gaps must lie in the allowed set A_m:
  m=3: {3} u {>=5};  m=4: {>=4};  m=5,6: {m} u {>=9}  (final spaces of the NN parents, HIGHER_ORDER.md);
H = t sum_i [2 - hop_i(+m) - hop_i(-m)]   (K_m with on-site 2t)
    - 2t * #(contact gaps)                  (equal contacts: a gap g in A_m is a contact if g-m not in A_m,
                                             so every residue word is t x a graph Laplacian, zero mode at J=0)
    - J * sum over label swaps of consecutive particles, for every residue difference k:
          pair gap gmin(k) -> gmin(-k), new left site x+s with s = k (mod m), all s whose move span is
          <= (minimal span for that k) + 2   (kinematic gap rule g = label difference; reproduces the derived
          q=3 XL+XS and q=1 XL+X02 move sets at m=3,4).
Sectors: residue composition x T^m momentum.  t = 1."""
import sys, json, time, itertools, numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh


def allowed_set(m):
    if m == 3: return lambda g: (g >= 3) & (g != 4)
    if m == 4: return lambda g: g >= 4
    return lambda g: (g == m) | (g >= 9)


def contact_gaps(m, gmax=60):
    ok = allowed_set(m)
    return [g for g in range(1, gmax) if ok(g) and not ok(g - m)]


def gmin(m, k):
    ok = allowed_set(m)
    return min(g for g in range(1, 5 * m + 10) if ok(g) and g % m == k % m)


def swap_moves(m):
    """list of (g, s, g2): pair at gap g (left x) -> left x+s, gap g2.  Both directions included."""
    mv = []
    for k in range(1, m):
        g, g2 = gmin(m, k), gmin(m, -k)
        opts = []
        for s in range(-3 * m, 3 * m + 1):
            if (s - k) % m: continue
            span = max(g, s + g2) - min(0, s) + 1
            opts.append((span, s))
        smin = min(o[0] for o in opts)
        mv += [(g, s, g2) for sp, s in opts if sp <= smin + 2]
    return sorted(set(mv))


def enum(m, L, comp):
    ok = allowed_set(m); N = sum(comp); comp = np.array(comp)
    g0 = min(g for g in range(1, 20) if ok(g))
    P = np.arange(L)[:, None]
    for k in range(1, N):
        last = P[:, -1]; rows = []
        for g in range(g0, L):
            if not ok(g): continue
            nx = last + g
            keep = (nx < L) & (nx + (N - k) * g0 <= P[:, 0] + L)
            if keep.any(): rows.append(np.hstack([P[keep], nx[keep, None]]))
        P = np.vstack(rows) if rows else np.zeros((0, k + 1), int)
        cnt = np.stack([(P % m == r).sum(1) for r in range(m)], 1)
        P = P[(cnt <= comp).all(1)]
    if N > 1: P = P[ok(P[:, 0] + L - P[:, -1])]
    cnt = np.stack([(P % m == r).sum(1) for r in range(m)], 1)
    return P[(cnt == comp).all(1)]


def keys(P):
    k = np.zeros(len(P), dtype=object)
    for j in range(P.shape[1]): k = k + np.array([1 << int(x) for x in P[:, j]], dtype=object)
    return k


def canon_conf(P, m, L):
    """canonical representative under T^m (cyclic shift by multiples of m): returns (rep tuple keys, shift)."""
    Pn = L // m
    best = None
    reps = []; sh = []
    for row in P:
        cands = []
        for j in range(Pn):
            cands.append((tuple(sorted((row + m * j) % L)), j))
        r, j = min(cands)
        reps.append(r); sh.append(j)
    return reps, np.array(sh)


def build(m, L, comp, kidx, J):
    ok = allowed_set(m); N = sum(comp); Pn = L // m
    P = enum(m, L, comp)
    reps, sh = canon_conf(P, m, L)
    uniq = sorted(set(reps)); rid = {r: i for i, r in enumerate(uniq)}
    per = np.zeros(len(uniq), int)
    for r in reps: per[rid[r]] += 1
    okb = (kidx * per) % Pn == 0
    bidx = -np.ones(len(uniq), int); bidx[okb] = np.arange(okb.sum())
    Kq = 2 * np.pi * kidx / Pn
    cont = set(contact_gaps(m)); moves = swap_moves(m)
    R, C, V = [], [], []
    cache = {}
    def lookup(conf):
        key = tuple(sorted(c % L for c in conf))
        if key in cache: return cache[key]
        cands = [(tuple(sorted((np.array(key) + m * j) % L)), j) for j in range(Pn)]
        r, j = min(cands)
        cache[key] = (rid.get(r), j); return cache[key]
    for r in uniq:
        a = rid[r]
        if not okb[a]: continue
        x = np.array(r); G = [(x[(i + 1) % N] - x[i]) % L if N > 1 else L for i in range(N)]
        E = 2 * N - 2 * sum(1 for g in G if g in cont) if N > 1 else 2
        R.append(bidx[a]); C.append(bidx[a]); V.append(E)
        def add(conf, amp):
            conf = sorted(c % L for c in conf)
            if N > 1:
                gg = [(conf[(i + 1) % N] - conf[i]) % L for i in range(N)]
                if not all(ok(g) and g > 0 for g in gg): return
            b, j = lookup(conf)
            if b is None or bidx[b] < 0: return
            # conf = T^{-m j} rep_b ; phase convention as in med.py
            R.append(bidx[b]); C.append(bidx[a]); V.append(amp * np.exp(-1j * Kq * j) * np.sqrt(per[a] / per[b]))
        for i in range(N):
            for d in (m, -m):
                y = list(x); y[i] += d; add(y, -1.0)
        if N > 1 and J:
            for i in range(N):
                jn = (i + 1) % N
                for g, s, g2 in moves:
                    if G[i] != g: continue
                    y = list(x); y[i] = x[i] + s; y[jn] = x[i] + s + g2
                    # ordering: new left particle carries the right label and vice versa (s = k mod m)
                    add(y, -J)
    H = sparse.csr_matrix((V, (R, C)), shape=(okb.sum(),) * 2)
    return H


def low(H):
    n = H.shape[0]
    if n == 0: return np.inf
    if n <= 1200: return float(np.linalg.eigvalsh(H.toarray())[0])
    return float(eigsh(H, k=1, which='SA', tol=1e-10)[0][0])


def comps(N, m):
    out = []
    def rec(pre, left):
        if len(pre) == m - 1: out.append(tuple(pre + [left])); return
        for a in range(left + 1): rec(pre + [a], left - a)
    rec([], N); return out


def canon(c):
    m = len(c); cands = []
    for s in range(m):
        cc = c[s:] + c[:s]; cands += [cc, tuple([cc[0]] + list(cc[1:][::-1]))]
    return min(cands)


def build_rs(m, L, comp, J, P=None):
    """Real-space (no momentum resolution) sparse H for one composition, vectorised."""
    ok = allowed_set(m); N = sum(comp)
    if P is None: P = enum(m, L, comp)
    n = len(P)
    base = np.int64(L) ** np.arange(N, dtype=np.int64)
    kP = P.astype(np.int64) @ base; order = np.argsort(kP); P = P[order]; kP = kP[order]
    cont = np.array(contact_gaps(m, L + 1))
    G = (np.roll(P, -1, 1) - P) % L
    if N > 1: G[:, -1] = (P[:, 0] + L - P[:, -1])
    E = 2.0 * N - (2.0 * np.isin(G, cont).sum(1) if N > 1 else 0)
    R, C, V = [np.arange(n)], [np.arange(n)], [E]
    def add(NP, src, amp):
        NP = np.sort(NP % L, 1)
        if N > 1:
            gg = np.diff(NP, axis=1); w = NP[:, 0] + L - NP[:, -1]
            v = ok(gg).all(1) & (gg > 0).all(1) & ok(w)
        else:
            v = np.ones(len(NP), bool)
        NP = NP[v]; src = src[v]
        k = NP.astype(np.int64) @ base
        pos = np.searchsorted(kP, k); pos[pos >= n] = 0
        good = kP[pos] == k
        R.append(pos[good]); C.append(src[good]); V.append(np.full(good.sum(), amp))
    idx = np.arange(n)
    for i in range(N):
        for d in (m, -m):
            NP = P.copy(); NP[:, i] += d; add(NP, idx, -1.0)
    if N > 1 and J:
        for i in range(N):
            jn = (i + 1) % N
            for g, s, g2 in swap_moves(m):
                msk = G[:, i] == g
                if not msk.any(): continue
                NP = P[msk].copy(); NP[:, i] = P[msk, i] + s; NP[:, jn] = P[msk, i] + s + g2
                add(NP, idx[msk], -J)
    H = sparse.csr_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))), shape=(n, n))
    assert abs(H - H.T).max() < 1e-12 if n else True
    return H


def low_rs(H, k=1):
    n = H.shape[0]
    if n == 0: return np.full(k, np.inf)
    if n <= 1500: return np.linalg.eigvalsh(H.toarray())[:k]
    kk = min(max(k, 4), n - 2)   # k=1 Lanczos misconverges on the degenerate J=0 zero modes
    return np.sort(eigsh(H, k=kk, which='SA', tol=1e-10, ncv=max(40, 3 * kk))[0])[:k]
