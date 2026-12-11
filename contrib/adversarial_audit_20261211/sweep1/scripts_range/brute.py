"""Independent ring-based feasibility test for class C_inv (no code shared with lb_linear.py).
On a ring of N words (L = N*l qubits), unknown Q (arbitrary complex r-qubit operator), H = sum_i T^i Q T^-i.
Conditions: for every legal sigma (alignment 0) and every tau != sigma:
    <tau|H|sigma> = <tau|P(h)|sigma>  if tau legal (alignment 0), else 0.
Variables decouple by difference pattern; only patterns reachable by the parent matter (others: Q-elements = 0).
h = random bond (mode 'herm': complex Hermitian, 'real': real symmetric, 'gen': complex general).
Returns relative residual of least squares for the worst pattern (0 => feasible).
"""
import itertools, sys
import numpy as np


def parent_elem(h, d, s, t):
    N = len(s)
    diff = [k for k in range(N) if s[k] != t[k]]
    if len(diff) == 1:
        k = diff[0]; a = s[(k - 1) % N]; z = s[(k + 1) % N]
        return h[a * d + t[k], a * d + s[k]] + h[t[k] * d + z, s[k] * d + z]
    if len(diff) == 2:
        k1, k2 = diff
        if (k1 + 1) % N == k2: pass
        elif (k2 + 1) % N == k1: k1, k2 = k2, k1
        else: return 0
        return h[t[k1] * d + t[k2], s[k1] * d + s[k2]]
    return 0


def run(W, r, N, mode='herm', seed=1):
    W = [tuple(w) for w in W]; d = len(W); l = len(W[0]); L = N * l
    rng = np.random.default_rng(seed)
    M = rng.normal(size=(d * d, d * d)) + (1j * rng.normal(size=(d * d, d * d)) if mode != 'real' else 0)
    h = M if mode == 'gen' else (M + M.conj().T) / 2
    widx = {w: i for i, w in enumerate(W)}
    pats = set()
    for a in W:
        for b in W:
            if a != b:
                D = [q for q in range(l) if a[q] != b[q]]; pats.add(tuple(D))
    doubles = set()
    for D1 in pats:
        for D2 in pats:
            doubles.add(tuple(sorted(set(D1) | {q + l for q in D2})))
    shapes = {tuple(q - G[0] for q in G) for G in pats | doubles}
    worst = 0.0; worst_shape = None
    states = list(itertools.product(range(d), repeat=N))
    for G in sorted(shapes):
        s = G[-1] + 1
        if s > r:
            return dict(feasible=False, reason='span', shape=G)
        rows = {}
        var = {}
        for st in states:
            bits = [b for k in st for b in W[k]]
            for p in range(l):
                tb = list(bits)
                for g in G: tb[(p + g) % L] ^= 1
                tw = []
                ok = True
                for k in range(N):
                    w = tuple(tb[k * l:(k + 1) * l])
                    if w not in widx: ok = False; break
                    tw.append(widx[w])
                tgt = parent_elem(h, d, st, tw) if ok else 0
                lhs = []
                for t in range(r - s + 1):
                    i = p - t
                    y = tuple(bits[(i + q) % L] for q in range(r))
                    lhs.append(var.setdefault((t, y), len(var)))
                key = tuple(sorted(lhs))
                rows.setdefault(key, set()).add(complex(np.round(tgt, 12)))
        # duplicate-lhs with different targets => infeasible immediately (still compute residual)
        keys = list(rows); A = np.zeros((sum(len(v) for v in rows.values()), len(var))); b = []
        i = 0
        for k in keys:
            for tv in rows[k]:
                A[i, list(k)] = 1; b.append(tv); i += 1
        b = np.array(b)
        if not np.any(b): continue
        x, *_ = np.linalg.lstsq(A, b, rcond=None)
        res = np.linalg.norm(A @ x - b) / np.linalg.norm(b)
        if res > worst: worst, worst_shape = res, G
    return dict(feasible=worst < 1e-8, resid=worst, shape=worst_shape)


if __name__ == '__main__':
    r = int(sys.argv[1]); N = int(sys.argv[2]); mode = sys.argv[3]
    W = [tuple(int(c) for c in w) for w in sys.argv[4:]]
    print(run(W, r, N, mode))
