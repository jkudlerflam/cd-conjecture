"""Independent pattern-term engine for the overlap adversary (does not import construction/ or nogo/ code).

States: ints, bit i = qubit i (leftmost qubit = bit 0).  A term (a, b, amp): strings over {0,1} of equal width;
H += amp |b><a| placed at every window position (ring: all L offsets, wrapping; open: 0..L-w).
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
from collections import deque


def s2i(s):
    return sum(1 << i for i, ch in enumerate(s) if ch == '1')


def i2s(x, L):
    return ''.join('1' if (x >> i) & 1 else '0' for i in range(L))


def neighbours(x, L, terms, pbc):
    """yield (y, amp) with <y|H|x> = amp (summing is the caller's job)."""
    s = i2s(x, L)
    ss = s + s if pbc else s
    for a, b, amp in terms:
        w = len(a)
        offs = range(L) if pbc else range(L - w + 1)
        for o in offs:
            if ss[o:o + w] == a:
                if a == b:
                    yield x, amp
                else:
                    y = list(s)
                    for k in range(w):
                        y[(o + k) % L] = b[k]
                    yield s2i(''.join(y)), amp


def build(basis, L, terms, pbc, closed=True):
    """sparse H on basis (list of ints). If closed, raise if H leaves the span."""
    idx = {x: i for i, x in enumerate(basis)}
    r, c, v = [], [], []
    leaks = 0
    for j, x in enumerate(basis):
        for y, a in neighbours(x, L, terms, pbc):
            if y in idx:
                r.append(idx[y]); c.append(j); v.append(a)
            else:
                leaks += 1
    if closed and leaks:
        raise RuntimeError(f'{leaks} leaks out of basis')
    D = len(basis)
    return sp.csr_matrix((v, (r, c)), shape=(D, D)), leaks


def bfs(seeds, L, terms, pbc):
    seen = set(seeds); q = deque(seeds); out = list(seeds)
    while q:
        x = q.popleft()
        for y, _ in neighbours(x, L, terms, pbc):
            if y not in seen:
                seen.add(y); q.append(y); out.append(y)
    return sorted(out)


def low(H, k=6):
    D = H.shape[0]
    if D <= 4000 or k > 50:
        return np.sort(np.linalg.eigvalsh(H.toarray().real if np.isrealobj(H.data) else H.toarray()))[:k]
    return np.sort(sla.eigsh(H.astype(float), k=min(k, D - 2), which='SA', return_eigenvectors=False))


def contained(a, b):
    """max over levels in a of distance to nearest level in b."""
    b = np.asarray(b)
    return max(np.min(np.abs(b - x)) for x in a)
