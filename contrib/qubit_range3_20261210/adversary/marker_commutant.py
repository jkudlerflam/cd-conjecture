"""Adversary: independent recomputation of constructions/README route (a) item 2 and item 3.
Space: one-site-invariant range-3 qubit Hamiltonians on a ring of L sites, H = sum_alpha c_alpha sum_i T^i S_alpha T^-i,
c real, S_alpha the 64 three-site Pauli strings. Constraint: [H, P] = 0 for diagonal projectors P, i.e. H_xy = 0 whenever
P(x) != P(y). Reports the dimension of the commutant and the rank of its off-diagonal part (Pauli strings with X or Y)."""
import itertools, json, sys
import numpy as np

L = int(sys.argv[1]) if len(sys.argv) > 1 else 8
I2 = np.eye(2); X = np.array([[0, 1], [1, 0]]); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1, -1])
P1 = [I2, X, Y, Z]
n = 2**L
states = np.arange(n)
bits = (states[:, None] >> np.arange(L)[None, :]) & 1      # bits[s, p]

def site_op_sum(lbl):
    """sum over translations of the Pauli string lbl (tuple of 3 indices) on sites i,i+1,i+2: sparse via dense small L."""
    H = np.zeros((n, n), complex)
    for i in range(L):
        # build operator by action on basis states
        M = np.ones(n, complex); tgt = states.copy()
        for k, a in enumerate(lbl):
            p = (i+k) % L; b = bits[:, p]
            if a == 1: tgt = tgt ^ (1 << p)
            elif a == 2: M = M * np.where(b == 0, 1j, -1j); tgt = tgt ^ (1 << p)
            elif a == 3: M = M * np.where(b == 0, 1, -1)
        H[tgt, states] += M
    return H

labels = list(itertools.product(range(4), repeat=3))
OPS = [site_op_sum(l) for l in labels]
offd = np.array([any(a in (1, 2) for a in l) for l in labels])

def commutant(projs):
    """projs: list of 0/1 arrays over states (diagonal projectors). Returns (dim, offdiag rank)."""
    mism = np.zeros((n, n), bool)
    for p in projs: mism |= (p[:, None] != p[None, :])
    idx = np.nonzero(mism)
    if len(idx[0]) == 0:
        A = np.zeros((1, 64))
    else:
        cols = [op[idx] for op in OPS]
        Cm = np.array(cols).T
        A = np.concatenate([Cm.real, Cm.imag], 0)
    # null space of A (real)
    u, s, vt = np.linalg.svd(A, full_matrices=False)
    rank = int((s > 1e-9 * max(s.max(), 1)).sum())
    Nsp = vt[rank:].T          # 64 x k
    # remove the kernel of c -> H (Pauli sums that vanish identically on the ring)
    G = np.array([op.reshape(-1) for op in OPS]).T  # n^2 x 64
    Hs = G @ Nsp
    hr = np.linalg.matrix_rank(np.concatenate([Hs.real, Hs.imag], 0), tol=1e-6) if Nsp.shape[1] else 0
    Ho = (G[:, offd] @ Nsp[offd]) if Nsp.shape[1] else np.zeros((1, 1))
    orank = np.linalg.matrix_rank(np.concatenate([Ho.real, Ho.imag], 0), tol=1e-6) if Nsp.shape[1] else 0
    return int(hr), int(orank)

def word_projs(W, k):
    out = []
    for j in range(L):
        w = np.zeros(n, int)
        for p in range(k): w = (w << 1) | bits[:, (j+p) % L]
        out.append(np.isin(w, [int(x, 2) for x in W]).astype(int))
    return out

if __name__ == '__main__':
    res = {}
    for k in (2, 3):
        words = [''.join(t) for t in itertools.product('01', repeat=k)]
        seen = set()
        for r_ in range(1, 2**k):
            for W in itertools.combinations(words, r_):
                orb = set()
                for flip in (0, 1):
                    for refl in (0, 1):
                        V = [w[::-1] if refl else w for w in W]
                        V = [''.join('1' if c == '0' else '0' for c in w) if flip else w for w in V]
                        orb.add(tuple(sorted(V)))
                rep = min(orb)
                if rep in seen: continue
                seen.add(rep)
                hr, orank = commutant(word_projs(rep, k))
                res[','.join(rep)] = dict(dim=hr, offdiag_rank=orank)
    nz = {k_: v for k_, v in res.items() if v['offdiag_rank'] > 0}
    # residue charges m = 2, 3 (L divisible), and m=2 plus extra charges
    def residue_projs(m):
        # conserving N_r for each r <=> commuting with all spectral projectors; use the count operators directly:
        out = []
        for rr in range(m):
            cnt = bits[:, [p for p in range(L) if p % m == rr]].sum(1)
            for v in np.unique(cnt): out.append((cnt == v).astype(int))
        return out
    def charge_projs(cnt):
        return [(cnt == v).astype(int) for v in np.unique(cnt)]
    N01 = sum((1-bits[:, p]) * bits[:, (p+1) % L] for p in range(L))
    N11 = sum(bits[:, p] * bits[:, (p+1) % L] for p in range(L))
    N1_1 = sum(bits[:, p] * bits[:, (p+2) % L] for p in range(L))
    N1 = bits.sum(1)
    extra = {}
    for m in ([2, 4] if L % 4 == 0 else [2]) + ([3] if L % 3 == 0 else []):
        extra['residues m=%d' % m] = commutant(residue_projs(m))
    for nm, c in [('N01', N01), ('N11', N11), ('N1_1', N1_1)]:
        extra['m=2 + ' + nm] = commutant(residue_projs(2) + charge_projs(c))
    extra['N1 + N01'] = commutant(charge_projs(N1) + charge_projs(N01))
    out = dict(L=L, n_families=len(res), n_with_offdiag=len(nz), with_offdiag=nz,
               charges={k_: dict(dim=v[0], offdiag_rank=v[1]) for k_, v in extra.items()})
    print(json.dumps(out, indent=1))
    json.dump(dict(out, all=res), open('marker_commutant_L%d.json' % L, 'w'), indent=1)
