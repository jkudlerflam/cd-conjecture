"""Which conserved local marker families leave off-diagonal range-3 qubit dynamics?

For a word set W of length k (k=2,3) let P_j = sum_{w in W} |w><w| on qubits j..j+k-1.
We find all one-site translation-invariant range-3 Hamiltonians H = sum_i T^i h T^-i
(h a real combination of the 64 Pauli strings on 3 sites) with [H, P_j] = 0 for all j,
on a ring of L qubits, and report the rank of the off-diagonal part of the solution space.
Exact linear algebra on all 2^L basis states (no truncation).
"""
import itertools, json, sys
import numpy as np

L = int(sys.argv[1]) if len(sys.argv) > 1 else 10
N = 2 ** L
states = np.arange(N)
bits = (states[:, None] >> np.arange(L)) & 1  # bit i = qubit i

def pauli_sum(s):
    """Return (rows, cols, vals) of sum_i T^i s T^-i, s a 3-letter string over IXYZ."""
    R, C, V = [], [], []
    for i in range(L):
        flip = 0
        ph = np.ones(N, complex)
        for k, p in enumerate(s):
            q = (i + k) % L
            b = bits[:, q]
            if p in 'XY':
                flip |= 1 << q
            if p == 'Z':
                ph *= 1 - 2 * b
            if p == 'Y':  # Y|b> = i(-1)^b |1-b>
                ph *= 1j * (1 - 2 * b)
        # matrix element <x^flip| H |x> = ph(x)
        R.append(states ^ flip); C.append(states); V.append(ph)
    return np.concatenate(R), np.concatenate(C), np.concatenate(V)

strings = [''.join(t) for t in itertools.product('IXYZ', repeat=3)]
mats = [pauli_sum(s) for s in strings]

def marker_vals(W, k):
    P = np.zeros(N, bool)
    for w in W:
        m = np.ones(N, bool)
        for t in range(k):
            m &= bits[:, t] == w[t]
        P |= m
    return P

def analyse(W, k):
    P = marker_vals(W, k)
    # constraint: for (x,y) with P differ, sum_s a_s H_s[x,y] = 0
    keys = {}
    rows = []
    for si, (R, C, V) in enumerate(mats):
        sel = (P[R] != P[C]) & (np.abs(V) > 0)
        for r, c, v in zip(R[sel], C[sel], V[sel]):
            key = (int(r), int(c))
            idx = keys.setdefault(key, len(keys))
            rows.append((idx, si, v))
    A = np.zeros((len(keys), 64), complex)
    for idx, si, v in rows:
        A[idx, si] += v
    A = np.vstack([A.real, A.imag]) if len(keys) else np.zeros((1, 64))
    u, s, vh = np.linalg.svd(A, full_matrices=True)
    rank = int((s > 1e-9).sum())
    null = vh[rank:]  # real coefficient vectors
    # off-diagonal part of each solution as a vector over (x,y), x!=y
    offkeys = {}
    vecs = []
    for a in null:
        d = {}
        for si, (R, C, V) in enumerate(mats):
            if abs(a[si]) < 1e-12:
                continue
            sel = R != C
            for r, c, v in zip(R[sel], C[sel], V[sel]):
                d[(int(r), int(c))] = d.get((int(r), int(c)), 0) + a[si] * v
        vecs.append(d)
        for key in d:
            offkeys.setdefault(key, len(offkeys))
    if not offkeys:
        return 0, null
    M = np.zeros((len(vecs), len(offkeys)), complex)
    for i, d in enumerate(vecs):
        for key, v in d.items():
            M[i, offkeys[key]] = v
    offrank = int((np.linalg.svd(M, compute_uv=False) > 1e-8).sum())
    return offrank, null

def canon(W, k):
    """canonical representative under bit flip and reflection"""
    forms = []
    for flip in (0, 1):
        for rev in (False, True):
            ws = sorted(tuple((b ^ flip) for b in (w[::-1] if rev else w)) for w in W)
            forms.append(tuple(ws))
    return min(forms)

if __name__ == '__main__':
    out = {}
    for k in (2, 3):
        words = list(itertools.product((0, 1), repeat=k))
        seen = set()
        for r in range(1, len(words)):
            for W in itertools.combinations(words, r):
                c = canon(W, k)
                if c in seen:
                    continue
                seen.add(c)
                offrank, null = analyse(W, k)
                name = ','.join(''.join(map(str, w)) for w in W)
                out[name] = offrank
                if offrank:
                    print(k, name, 'off-diagonal commutant rank', offrank, flush=True)
    json.dump({'L': L, 'offdiag_rank_by_marker_wordset': out}, open(f'markers_L{L}.json', 'w'), indent=1)
    print('done', len(out), 'marker families;', sum(1 for v in out.values() if v), 'with dynamics')
