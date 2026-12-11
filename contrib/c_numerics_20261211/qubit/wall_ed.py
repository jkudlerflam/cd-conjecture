"""Exact diagonalization of the OPEN wall-spacing qubit chain (independent of the tenpy MPO).

Checks (1) the open-chain ground state lies in the uniform tiling sector used to start DMRG, by comparing
the full-space ground energy with the logical SU(q) open chain plus lam*(m+1); (2) the family statement
p -> SU(p-1): with only spacing p in H, the uniformly tiled sector equals the SU(p-1) permutation chain.
usage: python3 wall_ed.py      (about a minute)
"""
import itertools, json, os
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla


def word(p, u):
    return [0] + [1] * u + [0] * (p - 1 - u)


def bits_to_int(b):
    return int(''.join(map(str, b)), 2)


def qubit_open(L, lam, PS, J=1.0):
    dim = 2 ** L
    st = np.arange(dim, dtype=np.int64)
    bit = lambda s, i: (s >> (L - 1 - i)) & 1
    diag = np.zeros(dim)
    for j in range(L - 1):
        diag += lam * ((bit(st, j) == 0) & (bit(st, j + 1) == 1))
    r, c, v = [], [], []
    for p in PS:
        q = p - 1; n = 2 * p + 2
        for u, w in itertools.combinations(range(1, q + 1), 2):
            a = word(p, u) + word(p, w) + [0, 1]; b = word(p, w) + word(p, u) + [0, 1]
            ia, ib = bits_to_int(a), bits_to_int(b)
            for j in range(L - n + 1):
                sh = L - n - j; mask = ((1 << n) - 1) << sh
                win = (st & mask) >> sh
                for x, y in ((ia, ib), (ib, ia)):
                    sel = np.nonzero(win == x)[0]
                    diag[sel] += -J
                    new = (st[sel] & ~mask) | (y << sh)
                    r.append(new); c.append(sel); v.append(np.full(sel.size, J))   # -J * (-1)
    H = sp.coo_matrix((np.concatenate(v), (np.concatenate(r), np.concatenate(c))), shape=(dim, dim)).tocsr() + sp.diags(diag)
    return H


def suq_open(q, m, J=1.0):
    dim = q ** m
    H = np.zeros((dim, dim))
    for s in range(dim):
        d = list(np.unravel_index(s, (q,) * m))
        for k in range(m - 1):
            t = d.copy(); t[k], t[k + 1] = t[k + 1], t[k]
            H[np.ravel_multi_index(t, (q,) * m), s] += J
            H[s, s] -= J
    return np.linalg.eigvalsh(H)


def suq_ring(q, m, J=1.0):
    dim = q ** m
    H = np.zeros((dim, dim))
    for s in range(dim):
        d = list(np.unravel_index(s, (q,) * m))
        for k in range(m):
            t = d.copy(); k2 = (k + 1) % m; t[k], t[k2] = t[k2], t[k]
            H[np.ravel_multi_index(t, (q,) * m), s] += J
            H[s, s] -= J
    return np.linalg.eigvalsh(H)


def tiled_ring_spectrum(p, m, J=1.0):
    """Literal qubit ring with only spacing p, restricted to the alignment-0 tiled sector; check closure."""
    q = p - 1; L = p * m; n = 2 * p + 2
    words = [word(p, u) for u in range(1, q + 1)]
    states = [sum((words[x] for x in cfg), []) for cfg in itertools.product(range(q), repeat=m)]
    ints = np.array([bits_to_int(s) for s in states]); order = {s: i for i, s in enumerate(ints)}
    H = np.zeros((len(ints), len(ints))); leak = 0.0
    full = (1 << L) - 1
    for u, w in itertools.combinations(range(1, q + 1), 2):
        a = word(p, u) + word(p, w) + [0, 1]; b = word(p, w) + word(p, u) + [0, 1]
        for j in range(L):
            for i0, s in enumerate(ints):
                win = [((s >> (L - 1 - ((j + t) % L))) & 1) for t in range(n)]
                for x, y in ((a, b), (b, a)):
                    if win == x:
                        H[i0, i0] -= J
                        t_ = s
                        for t in range(n):
                            pos = L - 1 - ((j + t) % L)
                            t_ = (t_ & ~(1 << pos) & full) | (y[t] << pos)
                        if t_ in order:
                            H[order[t_], i0] += J
                        else:
                            leak += 1
    return np.linalg.eigvalsh(H), leak


if __name__ == '__main__':
    out = dict(open_chain=[], family=[])
    for (p, m, lam) in [(3, 4, 0.0), (3, 5, 0.0), (3, 6, 0.0), (4, 3, 1.0), (4, 4, 1.0), (4, 4, 0.0), (3, 6, 1.0)]:
        L = p * m + 2
        H = qubit_open(L, lam, (3, 4))
        e = sla.eigsh(H, k=6, which='SA')[0]
        el = suq_open(p - 1, m)[0] + lam * (m + 1)
        rec = dict(p=p, m=m, L=L, lam=lam, E0_full=float(e.min()), E_tiled_sector=float(el),
                   ground_in_tiled_sector=bool(abs(e.min() - el) < 1e-9), low=list(map(float, np.sort(e))))
        print(json.dumps(rec), flush=True); out['open_chain'].append(rec)
    for p, m in [(3, 6), (4, 5), (5, 4), (6, 3), (7, 3)]:
        e, leak = tiled_ring_spectrum(p, m)
        ref = suq_ring(p - 1, m)
        rec = dict(p=p, q=p - 1, m=m, range=2 * p + 2, leak=leak, max_diff=float(np.abs(np.sort(e) - ref).max()))
        print(json.dumps(rec), flush=True); out['family'].append(rec)
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'wall_ed.json'), 'w'), indent=1)
