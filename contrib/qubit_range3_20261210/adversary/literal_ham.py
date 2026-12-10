"""Adversary: literal qubit Hamiltonian H_L = sum_i [K/l - K Gamma_i + Gamma_i h'_{F1(i),F2(i)} Gamma_i] on a ring of
L qubits, for a design of ../compiler/designs.json, built from scratch (own gate evaluation, own sparse assembly).
Exact test: (a) Hermiticity, (b) connected components of the literal matrix (no assumption on sectors),
(c) legal states span whole components (no leakage), (d) legal spectrum == parent ring spectrum (each level l times),
(e) lowest energy of every component not made of legal states, compared to E0_par(N)+K (l|L) or
K/l + E0_open(floor(L/l)) (l not dividing L).
usage: python3 literal_ham.py d L K bondtype seed [subalphabet_size]"""
import sys, json, itertools, time
import numpy as np, scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
sys.path.insert(0, '.')
from check_conditions import make_gate

def bond(d, kind, rng):
    if kind == 'random':
        X = rng.normal(size=(d*d, d*d)) + 1j*rng.normal(size=(d*d, d*d)); h = (X + X.conj().T)/2
    elif kind == 'weak':        # nearly flat bond: tiny binding energy
        X = rng.normal(size=(d*d, d*d)) + 1j*rng.normal(size=(d*d, d*d)); h = 1e-3*(X + X.conj().T)/2
    elif kind == 'projector':   # frustration-free-like: -|psi><psi| with an entangled psi, highly degenerate top
        v = rng.normal(size=d*d) + 1j*rng.normal(size=d*d); v /= np.linalg.norm(v); h = -np.outer(v, v.conj())
    elif kind == 'diag':        # classical bond with ties
        h = np.diag(rng.integers(-2, 1, size=d*d).astype(float))
    elif kind == 'heis':        # strongly binding: large negative spread
        X = rng.normal(size=(d*d, d*d)) + 1j*rng.normal(size=(d*d, d*d)); h = 30*(X + X.conj().T)/2
    return h - np.linalg.eigvalsh(h).max()*np.eye(d*d)

def parent_ring(hp, d, N):
    if N == 1:
        # a 1-site ring: bond acts on (site, site) -- the compiled ring with L=l has gate fields equal: skip
        return None
    Hs = np.zeros((d**N, d**N), complex)
    T = hp.reshape(d, d, d, d)
    for k in range(N):
        a, b = k, (k+1) % N
        # build operator h on sites a,b
        op = np.einsum('ijkl->ijkl', T)
        full = np.zeros((d,)*(2*N), complex)
        idx = np.indices((d,)*N).reshape(N, -1).T
        M = np.zeros((d**N, d**N), complex)
        for col, s in enumerate(idx):
            for a2 in range(d):
                for b2 in range(d):
                    v = T[a2, b2, s[a], s[b]]
                    if v == 0: continue
                    t = s.copy(); t[a] = a2; t[b] = b2
                    M[np.ravel_multi_index(t, (d,)*N), col] += v
        Hs += M
    return Hs

def open_E0(hp, d, n):
    if n <= 1: return 0.0
    H = np.zeros((d**n, d**n), complex)
    for k in range(n-1):
        H += np.kron(np.kron(np.eye(d**k), hp), np.eye(d**(n-k-2)))
    return np.linalg.eigvalsh(H).min()

def main(dd, L, K, kind, seed, sub=None):
    rec = [x for x in json.load(open('../compiler/designs.json')) if x['d'] == dd][0]
    gate, fields, A, l, r = make_gate(rec)
    d = len(A)
    rng = np.random.default_rng(seed)
    hp = bond(d, kind, rng)
    if sub:   # bond supported on a sub-alphabet (rest of C^d decoupled at the top level 0)
        P = np.zeros((d*d, d*d)); keep = [a*d+b for a in range(sub) for b in range(sub)]
        hs = bond(sub, kind, rng); hp = np.zeros((d*d, d*d), complex)
        for i, p in enumerate(keep):
            for j, q in enumerate(keep): hp[p, q] = hs[i, j]
    m = len(fields[0])
    T = np.zeros(2**r, bool)
    for c in range(2**r):
        T[c] = gate([(c >> (r-1-k)) & 1 for k in range(r)])
    letter = -np.ones(2**m, np.int64)
    for a, x in enumerate(A): letter[int(''.join(map(str, x)), 2)] = a
    n = 2**L; s = np.arange(n, dtype=np.int64)
    bit = lambda p: (s >> (p % L)) & 1
    diag = np.full(n, K*L/l)
    rows, cols, vals = [], [], []
    nact = np.zeros(n, np.int64)
    for i in range(L):
        w = np.zeros(n, np.int64)
        for k in range(r): w |= bit(i+k) << (r-1-k)
        on = T[w]; idx = s[on]; nact += on
        diag[on] -= K
        fpos = [[(i+q) % L for q in f] for f in fields]
        if len(set(fpos[0]) | set(fpos[1])) < 2*m:
            raise SystemExit('fields of a window overlap themselves (L too small)')
        def content(f, st):
            c = np.zeros(len(st), np.int64)
            for p in f: c = (c << 1) | ((st >> p) & 1)
            return c
        a = letter[content(fpos[0], idx)]; b = letter[content(fpos[1], idx)]
        assert (a >= 0).all() and (b >= 0).all()
        mask = sum(1 << p for f in fpos for p in f)
        enc = [[sum(int(x[t]) << f[t] for t in range(m)) for x in A] for f in fpos]
        base = idx & ~mask
        for a2 in range(d):
            for b2 in range(d):
                v = hp[a2*d+b2, a*d+b]
                nz = v != 0
                rows.append(base[nz] | enc[0][a2] | enc[1][b2]); cols.append(idx[nz]); vals.append(v[nz])
    rows.append(s); cols.append(s); vals.append(diag.astype(complex))
    H = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
    herm = abs(H - H.conj().T).max() if H.nnz else 0
    ncomp, lab = connected_components(abs(H) > 1e-14, directed=False)
    # legal states
    if rec['words'] is not None: W = [''.join(map(str, x)) for x in A]
    else: W = json.load(open('check_conditions.json'))[[x['d'] for x in json.load(open('../compiler/designs.json'))].index(dd)]['words_used']
    legal = set()
    if L % l == 0:
        N = L//l
        for i0 in range(l):
            for word in itertools.product(range(d), repeat=N):
                st = ''.join(W[a] for a in word)
                st = st[-i0:] + st[:-i0] if i0 else st     # rotate by i0
                legal.add(sum(int(ch) << p for p, ch in enumerate(st)))
    legal = np.array(sorted(legal), np.int64)
    islegal = np.zeros(n, bool); islegal[legal] = True
    # components: leakage = a component containing both legal and illegal states (vectorised)
    from scipy.sparse.linalg import eigsh
    nl = np.bincount(lab, weights=islegal.astype(float), minlength=ncomp); tot = np.bincount(lab, minlength=ncomp)
    leak = int(((nl > 0) & (nl < tot)).sum()); maxcomp = int(tot.max())
    worst_comp = None
    Hd = H.diagonal().real
    legal_eigs = np.linalg.eigvalsh(H[legal][:, legal].toarray()) if len(legal) else np.array([])
    ill = np.nonzero(~islegal)[0]
    Hi = H[ill][:, ill].tocsr()
    # lower bound check: min over illegal part. eigsh on (Hi) smallest algebraic, cross-checked by the diagonal min
    try:
        e = eigsh(Hi, k=1, which='SA', tol=1e-12, maxiter=20000)[0][0]
    except Exception as ex:
        e = np.nan
    # exact cross-check on the components that contain the 200 lowest-diagonal illegal states
    illegal_min = e
    cand = ill[np.argsort(Hd[ill])[:200]]
    exact_min = np.inf
    for c in np.unique(lab[cand]):
        members = np.nonzero(lab == c)[0]
        ev = np.linalg.eigvalsh(H[members][:, members].toarray()).min()
        if ev < exact_min: exact_min = ev; worst_comp = (len(members), int(nact[members].max()))
    out = dict(d=dd, r=r, l=l, L=L, K=K, bond=kind, seed=seed, sub=sub, dim=n, nnz=int(H.nnz), herm_err=float(herm),
               n_components=int(ncomp), max_comp=int(maxcomp), leak_components=leak, n_legal=len(legal),
               theorem_hypothesis=bool(L % l == 0 and L >= 2*r-1))
    if L % l == 0:
        N = L//l
        Hp = parent_ring(hp, d, N)
        ep = np.sort(np.linalg.eigvalsh(Hp)); E0 = ep[0]
        le = np.sort(np.array(legal_eigs))
        out['legal_spec_err'] = float(abs(le - np.repeat(ep, l)).max()) if len(le) == l*len(ep) else 'size mismatch %d vs %d' % (len(le), l*len(ep))
        out['bound'] = float(E0 + K)
    else:
        out['bound'] = float(K/l + open_E0(hp, d, L//l))
    out['illegal_min'] = float(illegal_min); out['margin'] = float(illegal_min - out['bound'])
    out['worst_comp(size,gates)'] = worst_comp; out['exact_min_low_components'] = float(exact_min)
    return out

if __name__ == '__main__':
    a = sys.argv[1:]
    t = time.time()
    o = main(int(a[0]), int(a[1]), float(a[2]), a[3], int(a[4]), int(a[5]) if len(a) > 5 else None)
    o['sec'] = round(time.time()-t, 1)
    print(json.dumps(o), flush=True)
