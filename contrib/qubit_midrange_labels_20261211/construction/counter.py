"""Counter-jets and span analysis.

Idea: with jets of range <= R, any unwanted effective term (on P4, any order) whose support has span <= R can be
cancelled by a DIRECT range-R jet at the same order (its P4 projection is exactly that order's change).  The
irreducible content of a composite construction is therefore its effective terms of span > R.
fit_counter() finds the direct range-R jet cancelling a given P4 matrix; span_report() lists the connected
one- and two-particle elements of an effective change by span."""
import itertools
import numpy as np
from analyze import occ, mi

BRANCH = {1: dict(m=4, ok=lambda g: g >= 4), 3: dict(m=3, ok=lambda g: g >= 3 and g != 4)}


def local_patterns(q, R, ok=None):
    ok = ok or BRANCH[q]['ok']; pats = []
    for N in range(0, R + 1):
        for c in itertools.combinations(range(R), N):
            if all(ok(c[i + 1] - c[i]) for i in range(N - 1)):
                pats.append(sum(1 << j for j in c))
    return pats


def unit_maps(L, words, R, pats):
    """For each window pattern c: list over (x) of (column index, base bits, site list)."""
    idx = {int(s): i for i, s in enumerate(words)}
    table = {c: [] for c in pats}
    for x in range(L):
        sites = [(x + j) % L for j in range(R)]
        mask = sum(1 << s for s in sites)
        for i, s in enumerate(words):
            s = int(s); c = sum(((s >> site) & 1) << j for j, site in enumerate(sites))
            if c in table:
                table[c].append((i, s & ~mask, sites))
    return idx, table


def union_span(words, L):
    """S[f, i] = span (smallest arc) of occ(i) u occ(f)."""
    n = len(words); S = np.zeros((n, n), int)
    occs = [occ(s, L) for s in words]
    for i in range(n):
        for f in range(n):
            pts = sorted(set(occs[i]) | set(occs[f]))
            if not pts:
                continue
            S[f, i] = min(sorted((y - p) % L for y in pts)[-1] + 1 for p in pts)
    return S


def fit_counter(L, q, words, target, R, parity=None, ok=None, mask=None):
    """Least-squares Hermitian local operator w (2^R x 2^R, supported on P4-compatible patterns) whose ring sum,
    restricted to P4, equals -target.  parity: required parity of (N_out - N_in) (None = any).
    Returns w, residual (max abs over the fitted P4 matrix elements)."""
    pats = local_patterns(q, R, ok)
    idx, table = unit_maps(L, words, R, pats)
    n = len(words)
    pairs = []
    for a, r in enumerate(pats):
        for b, c in enumerate(pats):
            if b > a:
                continue
            dN = bin(r).count('1') - bin(c).count('1')
            if parity is not None and dN % 2 != parity % 2:
                continue
            pairs.append((r, c))
    cols = []
    for r, c in pairs:
        M = np.zeros((n, n), complex)
        for (i, base, sites) in table[c]:
            out = base | sum(((r >> j) & 1) << site for j, site in enumerate(sites))
            k = idx.get(out)
            if k is not None:
                M[k, i] += 1
        if r != c:
            M2 = M.T.copy()                     # |c><r| part (Hermitian partner), real coefficient
            cols.append(('re', r, c, M + M2)); cols.append(('im', r, c, 1j * M - 1j * M2))
        else:
            cols.append(('re', r, c, M))
    A = np.array([C[3].ravel() for C in cols]).T
    b = -np.asarray(target).ravel()
    if mask is not None:
        keep = np.asarray(mask).ravel()
        Afull, bfull = A, b
        A, b = A[keep], b[keep]
    Ar = np.vstack([A.real, A.imag]); br = np.concatenate([b.real, b.imag])
    coef, *_ = np.linalg.lstsq(Ar, br, rcond=None)
    res = float(np.abs(A @ coef - b).max(initial=0))
    w = np.zeros((1 << R, 1 << R), complex)
    for (kind, r, c, _), x in zip(cols, coef):
        if abs(x) < 1e-13:
            continue
        if kind == 're':
            w[r, c] += x
            if r != c:
                w[c, r] += x
        else:
            w[r, c] += 1j * x; w[c, r] += -1j * x
    return w, res


def span_report(words, D, L, m, tol=1e-8):
    """Connected elements of D (P4 x P4) for N<=2 inputs/outputs with the one-body part subtracted.
    Returns list of dicts (in, out, amp, span, kind)."""
    nn = np.array([bin(int(s)).count('1') for s in words])
    idx = {int(s): i for i, s in enumerate(words)}
    one = {}
    i1 = [i for i in range(len(words)) if nn[i] == 1]
    for a in i1:
        for b in i1:
            if abs(D[a, b]) > tol:
                one[mi(occ(words[a], L)[0] - occ(words[b], L)[0], L)] = D[a, b]
    src = {}
    i0 = [i for i in range(len(words)) if nn[i] == 0]
    out = []
    i2 = [i for i in range(len(words)) if nn[i] <= 2]
    for i in i2:
        for f in i2:
            I = occ(words[i], L); F = occ(words[f], L)
            amp = D[f, i]
            if nn[i] == 2 and nn[f] == 2:
                # subtract the one-body part: the common particle stays, the other hops (even if D[f,i] = 0: blocking)
                common = set(I) & set(F)
                if len(common) == 1:
                    (a,) = set(I) - common; (b,) = set(F) - common
                    amp = amp - one.get(mi(b - a, L), 0)
                elif len(common) == 2:
                    amp = amp - 2 * D[i1[0], i1[0]] + (D[i0[0], i0[0]] if i0 else 0)
            if abs(amp) < tol:
                continue
            pts = sorted(set(I) | set(F))
            best = L
            for p in pts:
                rel = sorted((y - p) % L for y in pts)
                best = min(best, rel[-1] + 1)
            out.append(dict(inp=I, out=F, amp=complex(amp), span=best, N=(len(I), len(F))))
    return out, one
