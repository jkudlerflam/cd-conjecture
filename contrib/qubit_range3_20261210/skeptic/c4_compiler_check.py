"""Independent literal check of the fixed-range compiler (contrib/qubit_fixed_range_compiler_20261210/PROOF.md).
Own code, written from the PROOF.md definitions only.  l=5 code {00011, 01011} (Lemma 4 family, d=2) and
l=6 code {000011, 001011, 010011} (d=3)."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, itertools, sys
rng = np.random.default_rng(11)

def cbf(code):
    l = len(code[0])
    for u in code:
        for v in code:
            for m in range(1, l):
                if u[:m] == v[l - m:]: return False
    return True

def build(L, code, h, K):
    l = len(code[0]); d = len(code)
    cval = [int(w, 2) for w in code]; lookup = {v: a for a, v in enumerate(cval)}
    dim = 2 ** L; idx = np.arange(dim, dtype=np.int64)
    bit = lambda p: (idx >> (L - 1 - (p % L))) & 1
    W = np.zeros((L, dim), np.int64)
    for i in range(L):
        for t in range(l): W[i] = (W[i] << 1) | bit(i + t)
    Cidx = np.full((L, dim), -1)
    for v, a in lookup.items(): Cidx[i if False else slice(None)][W == v] = a
    C = (Cidx >= 0).astype(float)
    P = sum(1 - (l - 1) * C[i] - C[i] * C[(i + l) % L] for i in range(L))
    rows, cols, vals = [np.arange(dim)], [np.arange(dim)], [K * P]
    for i in range(L):
        j = (i + l) % L
        m = (C[i] > 0) & (C[j] > 0)
        src = idx[m]; a = Cidx[i][m]; b = Cidx[j][m]
        # clear the 2l bits
        clear = np.zeros_like(src)
        for t in range(2 * l): clear |= (1 << (L - 1 - ((i + t) % L)))
        base = src & ~clear
        for a2 in range(d):
            for b2 in range(d):
                new = base.copy()
                word = cval[a2] << l | cval[b2]
                for t in range(2 * l):
                    if (word >> (2 * l - 1 - t)) & 1: new |= (1 << (L - 1 - ((i + t) % L)))
                v = h[a2 * d + b2, a * d + b]
                rows.append(new); cols.append(src); vals.append(v)
    H = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(dim, dim)).tocsr()
    return H, P

def parent_ring(h, N, d):
    H = 0
    for k in range(N):
        if N == 2 and k == 1:   # ring of 2: bonds (0,1) and (1,0)
            S = np.eye(d * d).reshape(d, d, d, d).transpose(1, 0, 2, 3).reshape(d * d, d * d)  # swap
            H = H + S @ h @ S; continue
        op = np.kron(np.kron(np.eye(d ** k), h), np.eye(d ** (N - k - 2))) if k + 2 <= N else None
        if op is None:  # wrap bond (N-1, 0)
            S = np.eye(d ** N).reshape([d] * N * 2)
            perm = [N - 1] + list(range(N - 1))
            Pm = np.eye(d ** N).reshape([d] * N + [d ** N]).transpose(perm + [N]).reshape(d ** N, d ** N)
            base = np.kron(h, np.eye(d ** (N - 2)))
            op = Pm.T @ base @ Pm
        H = H + op
    return H

def parent_open(h, N, d):
    if N < 2: return np.zeros((d ** N, d ** N))
    return sum(np.kron(np.kron(np.eye(d ** k), h), np.eye(d ** (N - k - 2))) for k in range(N - 1))

def rand_h(d, kind):
    if kind == 'random':
        A = rng.normal(size=(d * d, d * d)) + 1j * rng.normal(size=(d * d, d * d)); h = (A + A.conj().T) / 2
    elif kind == 'swap':
        h = np.eye(d * d).reshape(d, d, d, d).transpose(1, 0, 2, 3).reshape(d * d, d * d).astype(complex)
    return h - np.max(np.linalg.eigvalsh(h)) * np.eye(d * d)    # shift so h <= 0 (PROOF convention)

cases = [(['00011', '01011'], 2), (['000011', '001011', '010011'], 3)]
for code, d in cases:
    assert cbf(code), code
    l = len(code[0])
    for kind in ('random', 'swap'):
        h = rand_h(d, kind)
        # sanity check that the parent ring builder is right on N=3 via alternative
        for L in sorted(set([2 * l, 3 * l, 2 * l + 1, 2 * l + 3, 3 * l - 1])):
            if 2 ** L > 2 ** 18: continue
            for K in (0.02, 1.0):
                H, P = build(L, code, h, K)
                herm = abs(H - H.getH()).max()
                legal = P < 0.5; ill = ~legal
                coupling = abs(H[legal][:, ill]).max() if legal.any() else 0.0
                Hill = H[ill][:, ill]
                emin_ill = sla.eigsh(Hill, k=1, which='SA')[0][0] if Hill.shape[0] > 2000 else np.linalg.eigvalsh(Hill.toarray())[0]
                N = L // l
                msg = f"code l={l} d={d} h={kind} L={L} K={K}: herm {herm:.1e}, legal dim {legal.sum()} "
                if L % l == 0:
                    ep = np.linalg.eigvalsh(parent_ring(h, N, d))
                    el = np.linalg.eigvalsh(H[legal][:, legal].toarray())
                    rep = np.sort(np.repeat(ep, l))
                    msg += f"(=l d^N {l * d ** N}), legal-illegal coupling {coupling:.1e}, |legal spec - l x parent| {np.abs(el - rep).max():.1e}, "
                    msg += f"illegal min - (E0par+K) = {emin_ill - (ep[0] + K):.4f}"
                else:
                    eo = np.linalg.eigvalsh(parent_open(h, N, d))[0]
                    msg += f"(should be 0); global min - (K+E0open(floor(L/l))) = {emin_ill - (K + eo):.4f}"
                print(msg, flush=True)
