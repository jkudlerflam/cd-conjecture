"""Adversary: independent re-derivation of the lowerbound/ Theorem A necessary condition (*).

Written from the README definition only (does not import lowerbound/ code).  For a word set W (length l, alignment 0)
and range r, decide numerically whether the off-diagonal conditions
    sum_{windows i containing E+p} <sigma'|_{win i} Q |sigma|_{win i}> = <J^-1 sigma'|P(h)|J^-1 sigma>  (or 0 if illegal)
are solvable for Q, for a random complex h (solvable for random h  <=>  solvable for all h, since the solvable set is a
linear subspace).  Unknowns: f[E, t, window content]; equations enumerated from local contexts on an infinite line
(equivalent to rings N >= 2r+4).  Solvability per shape E: rank test of [A | b] vs A with numpy.

Usage: python3 lb_indep.py r d [lmin lmax]  -> brute force over all d-subsets of all candidate lists (Lemma 3/4
reduction, re-derived: word = data(min(l, r-l)) + const suffix) and print the number passing.
"""
import itertools, sys, json
import numpy as np


def hs_generic(hs):
    return all(np.count_nonzero(h) == h.size for h in hs)


def shapes_of(W, l):
    """all difference shapes of one-word and two-adjacent-word changes, with span; returns dict shape->span"""
    out = {}
    d = len(W)
    for a in range(d):
        for a2 in range(d):
            if a2 == a: continue
            E = [q for q in range(l) if W[a][q] != W[a2][q]]
            out[tuple(x - E[0] for x in E)] = 1
            for b in range(d):
                for b2 in range(d):
                    if b2 == b: continue
                    E2 = E + [l + q for q in range(l) if W[b][q] != W[b2][q]]
                    out[tuple(x - E2[0] for x in E2)] = 1
    return {E: E[-1] + 1 for E in out}


def solvable(W, r, rng, nh=2, return_detail=False, hs=None):
    W = [tuple(w) for w in W]; d = len(W); l = len(W[0])
    idx = {w: i for i, w in enumerate(W)}
    if hs is None:
        hs = [rng.normal(size=(d * d, d * d)) + 1j * rng.normal(size=(d * d, d * d)) for _ in range(nh)]
    nh = len(hs)
    sh = shapes_of(W, l)
    for E, s in sh.items():
        if s > r and hs_generic(hs) :
            return (False, 'span', E) if return_detail else False
    for E, s in sh.items():
        rows = {}   # key: tuple of column ids -> list of rhs vectors
        cols = {}
        for phi in range(l):
            p = phi            # change starts at bit p; word 0 = [0,l)
            lo = p - (r - s); hi = p + r     # LHS bits [lo, hi)
            kmin = lo // l - 1; kmax = (hi - 1) // l + 1
            nw = kmax - kmin + 1
            for labs in itertools.product(range(d), repeat=nw):
                bits = []
                for a in labs: bits.extend(W[a])
                base = kmin * l
                sig = bits
                sig2 = list(sig)
                for q in E: sig2[p + q - base] ^= 1
                # decode sig2 on changed words
                ch = sorted(set((p + q) // l for q in E))
                lab2 = list(labs); legal = True
                for k in ch:
                    blk = tuple(sig2[(k - kmin) * l:(k - kmin + 1) * l])
                    if blk not in idx: legal = False; break
                    lab2[k - kmin] = idx[blk]
                rhs = np.zeros(nh, complex)
                if legal:
                    diff = [k for k in range(nw) if lab2[k] != labs[k]]
                    if len(diff) == 1:
                        k = diff[0]; assert 0 < k < nw - 1
                        for j, h in enumerate(hs):
                            x, a, a2, z = labs[k - 1], labs[k], lab2[k], labs[k + 1]
                            rhs[j] = h[x * d + a2, x * d + a] + h[a2 * d + z, a * d + z]
                    elif len(diff) == 2 and diff[1] == diff[0] + 1:
                        k = diff[0]; a, b, a2, b2 = labs[k], labs[k + 1], lab2[k], lab2[k + 1]
                        for j, h in enumerate(hs):
                            rhs[j] = h[a2 * d + b2, a * d + b]
                key = []
                for t in range(r - s + 1):
                    i = p - t
                    y = tuple(sig[i - base:i - base + r])
                    c = (t, y)
                    if c not in cols: cols[c] = len(cols)
                    key.append(cols[c])
                key = tuple(sorted(key))
                rows.setdefault(key, []).append(rhs)
        # quick duplicate-lhs test
        for key, lst in rows.items():
            for v in lst[1:]:
                if np.max(np.abs(v - lst[0])) > 1e-9:
                    return (False, 'dup-lhs', E) if return_detail else False
        keys = list(rows)
        if not any(np.max(np.abs(rows[k][0])) > 1e-12 for k in keys):
            continue
        A = np.zeros((len(keys), len(cols)))
        B = np.array([rows[k][0] for k in keys])
        for i, k in enumerate(keys):
            for c in k: A[i, c] += 1
        rA = np.linalg.matrix_rank(A)
        rAB = np.linalg.matrix_rank(np.hstack([A, B]))
        if rAB > rA:
            return (False, 'combination', E) if return_detail else False
    return (True, None, None) if return_detail else True


def candidates(r, l):
    m = min(l, r - l)
    for c in itertools.product((0, 1), repeat=l - m):
        yield c, [tuple(x) + c for x in itertools.product((0, 1), repeat=m)]


if __name__ == '__main__':
    r, d = int(sys.argv[1]), int(sys.argv[2])
    lmin = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    lmax = int(sys.argv[4]) if len(sys.argv) > 4 else r - 1
    rng = np.random.default_rng(1)
    tot = 0; npass = 0; passing = []; kinds = {}
    for l in range(lmin, lmax + 1):
        for c, cand in candidates(r, l):
            if len(cand) < d: continue
            for S in itertools.combinations(cand, d):
                # Lemma 3: position 0 must vary (else equivalent to a rotated set, covered elsewhere)
                tot += 1
                ok, kind, E = solvable(list(S), r, rng, return_detail=True)
                kinds[kind] = kinds.get(kind, 0) + 1
                if ok:
                    npass += 1; passing.append([''.join(map(str, w)) for w in S])
    print(json.dumps(dict(r=r, d=d, lmin=lmin, lmax=lmax, sets=tot, passing=npass, kinds=kinds, examples=passing[:6])))
