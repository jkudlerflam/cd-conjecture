"""Particle-number-capped, translation-reduced version of the adversary's Schur hierarchy (advhier.py).
Stage 1 (blockade elimination, diagonal D) is done sparse in real space on the basis {N <= NCAP};
stages 2 and 3 (dense P∖P2 and P2∖P4 inverses) are done per lattice momentum K on orbit representatives;
the des Cloizeaux H_eff (orders 6, 7) is rebuilt in real space for external states with N <= NEXT.
Microscopic chain = micro.default_jets(q) (NN, imported) + range-R pattern jets (same spec format as advhier).
Exactness of the N cap: an order-k vertex changes N by <= k and the leading operators of stages 2,3 conserve N
(checked at run time), so an order-n element between N_ext states only visits N <= N_ext + n//2.
usage: python khier.py L [NCAP] [NEXT]  (env SWAP=K8, CASES=base,swap,all)"""
import sys, os, json, time, itertools, numpy as np
from scipy import sparse
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../qubit_mobile_labels_20261210/exchange_order'))
sys.path.insert(0, os.path.join(HERE, '../adversary'))
import micro
from advhier import classify, summarize, irreducible, irr_summary, occ, cspan

TOL = 1e-9


def make_basis(L, ncap):
    out = []
    for n in range(ncap + 1):
        for c in itertools.combinations(range(L), n):
            out.append(sum(1 << j for j in c))
    return np.array(sorted(out), dtype=np.int64)


def apply_entries(basis, L, entries):
    """entries: list of (sites, inb, outb, amp) directed (no h.c.), each applied at every translation."""
    R, C, V = [], [], []
    for offs, inb, outb, amp in entries:
        for x in range(L):
            sites = [(x + o) % L for o in offs]
            assert len(set(sites)) == len(sites)
            mask = vin = vout = 0
            for st, a, b in zip(sites, inb, outb):
                mask |= 1 << st; vin |= a << st; vout |= b << st
            ci = np.flatnonzero((basis & mask) == vin)
            new = (basis[ci] & ~mask) | vout
            ri = np.searchsorted(basis, new)
            ri[ri >= len(basis)] = 0
            ok = basis[ri] == new
            R.append(ri[ok]); C.append(ci[ok]); V.append(np.full(ok.sum(), amp))
    if not R:
        return sparse.csr_matrix((len(basis),) * 2)
    return sparse.csr_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))), shape=(len(basis),) * 2)


def spec_entries(spec):
    out = []
    for offs, inb, outb, amp in spec:
        out.append((offs, inb, outb, amp))
        out.append((offs, outb, inb, np.conj(amp)))
    return out


def microscopic(L, q, extra, order, energy, basis):
    J = micro.default_jets(q)
    H = []
    I = sparse.identity(len(basis), format='csr')
    for k in range(order + 1):
        d = J.get(k, {})
        bd = {key: d[key] for key in micro.KEYS if key in d}
        ent = []
        if bd:
            h = micro.bond4(**bd)
            for r in range(4):
                for c in range(4):
                    if abs(h[r, c]) > 0:
                        ent.append(((0, 1), (c >> 1, c & 1), (r >> 1, r & 1), h[r, c]))
        M = apply_entries(basis, L, ent)
        if d.get('s', 0): M = M + d['s'] * L * I
        if k == 6 and energy: M = M - energy * I
        if k in extra: M = M + apply_entries(basis, L, spec_entries(extra[k]))
        assert M.nnz == 0 or np.abs(M.data.imag).max() < 1e-14
        H.append(sparse.csr_matrix(M.real))
    return H


def schur_sparse(H, keep):
    dim = H[0].shape[0]
    rem = np.setdiff1d(np.arange(dim), keep)
    d = np.asarray(H[0].diagonal())[rem]
    assert d.min() > 1e-9
    Di = sparse.diags(1 / d)
    A = [h[keep][:, keep] for h in H]; B = [h[rem][:, keep].tocsr() for h in H]
    Cm = [h[rem][:, rem].tocsr() for h in H]
    X = [None]; S = [A[0]]
    for n in range(1, len(H)):
        r = B[n].copy()
        for k in range(1, n): r = r - Cm[k] @ X[n - k]
        X.append((Di @ r).tocsr())
        s = A[n].copy()
        for k in range(1, n): s = s - B[k].T @ X[n - k]
        S.append(sparse.csr_matrix(s))
    return S


def orbits(states, L):
    mask = (1 << L) - 1
    rots = np.empty((L, len(states)), dtype=np.int64)
    s = states.copy()
    for j in range(L):
        rots[j] = s
        s = ((s << 1) | (s >> (L - 1))) & mask
    rep = rots.min(axis=0)
    jmin = rots.argmin(axis=0)               # T^j s = rep  ->  s = T^{-j} rep
    shift = (-jmin) % L
    per = np.full(len(states), L)
    for j in range(L - 1, 0, -1):
        per[rots[j] == states] = j
    return rep, shift, per


class Reduced:
    def __init__(self, states, L):
        self.L = L
        self.states = states
        rep, self.shift, per = orbits(states, L)
        self.reps, self.oid = np.unique(rep, return_inverse=True)
        self.per = np.zeros(len(self.reps), int); self.per[self.oid] = per
        self.isrep = states == rep
        self.N = np.array([bin(int(r)).count('1') for r in self.reps])

    def comp(self, n):
        return np.flatnonzero((n * self.per) % self.L == 0)

    def prep(self, M):
        M = M.tocsc()[:, np.flatnonzero(self.isrep)].tocoo()
        cols = np.flatnonzero(self.isrep)[M.col]
        ro, co, l = self.oid[M.row], self.oid[cols], self.shift[M.row]
        return ro, co, l, M.data * np.sqrt(self.per[co] / self.per[ro])

    def block(self, pre, n):
        """prepared real-space M -> dense block at momentum 2 pi n / L on comp(n) orbits."""
        ro, co, l, w = pre
        idx = self.comp(n); pos = -np.ones(len(self.reps), int); pos[idx] = np.arange(len(idx))
        ok = (pos[ro] >= 0) & (pos[co] >= 0)
        ph = np.exp(2j * np.pi * n * np.arange(self.L) / self.L)
        return sparse.coo_matrix((w[ok] * ph[l[ok]], (pos[ro[ok]], pos[co[ok]])), shape=(len(idx),) * 2).toarray()


def schur_dense(S, keep):
    n0 = S[0].shape[0]
    rem = np.setdiff1d(np.arange(n0), keep)
    assert np.abs(S[0][keep]).max(initial=0) < 1e-9
    D = S[0][np.ix_(rem, rem)]
    if len(rem):
        ev = np.linalg.eigvalsh(D); assert ev.min() > 1e-9, ev.min(); Di = np.linalg.inv(D); g = ev.min()
    else:
        Di = D; g = np.inf
    A = [s[np.ix_(keep, keep)] for s in S]; B = [s[np.ix_(rem, keep)] for s in S]
    Cm = [s[np.ix_(rem, rem)] for s in S]
    X = [None]; out = [A[0]]
    for n in range(1, len(S)):
        r = B[n].copy()
        for k in range(1, n): r -= Cm[k] @ X[n - k]
        X.append(Di @ r)
        s = A[n].copy()
        for k in range(1, n): s -= B[k].conj().T @ X[n - k]
        out.append(s)
    return out, g


def hier_K(L, q, extra, order, energy, basis, info):
    H = microscopic(L, q, extra, order, energy, basis)
    d0 = np.asarray(H[0].diagonal())
    assert abs(H[0] - sparse.diags(d0)).max() < 1e-12
    keepP = np.flatnonzero(np.abs(d0) < 1e-9)
    S = schur_sparse(H, keepP); del H
    info['o1'] = float(abs(S[1]).max()) if S[1].nnz else 0.
    S = S[2:]
    Pst = basis[keepP]
    red = Reduced(Pst, L)
    Np = np.array([bin(int(s)).count('1') for s in Pst])
    S0 = S[0].tocoo()
    info['S0_Nchange'] = float(np.abs(S0.data[Np[S0.row] != Np[S0.col]]).max(initial=0))
    rowmax = np.zeros(len(Pst)); np.maximum.at(rowmax, S0.row, np.abs(S0.data))
    inP2 = np.zeros(len(red.reps), bool); inP2[red.oid[rowmax < 1e-9]] = True
    pres = [red.prep(s) for s in S]; del S
    # self-test: S0 reconstructed from its K blocks
    info['P'] = len(Pst); info['P_orbits'] = len(red.reps)
    Kb = {}; g2 = np.inf; k4max = {}
    for n in range(L):
        idx = red.comp(n)
        Sn = [red.block(p, n) for p in pres]
        keep = np.flatnonzero(inP2[idx])
        K, g = schur_dense(Sn, keep); g2 = min(g2, g)
        info['o3'] = max(info.get('o3', 0), float(np.abs(K[1]).max(initial=0)))
        K = K[2:]
        orb = idx[keep]
        Nk = red.N[orb]
        info['K0_Nchange'] = max(info.get('K0_Nchange', 0.), float(np.abs(K[0][Nk[:, None] != Nk[None, :]]).max(initial=0)))
        rm = np.abs(K[0]).max(axis=1, initial=0)
        for o, v in zip(orb, rm): k4max[o] = max(k4max.get(o, 0), v)
        Kb[n] = (orb, K)
    del pres
    inP4 = {o for o, v in k4max.items() if v < 1e-9}
    Fb = {}; g4 = np.inf
    for n in range(L):
        orb, K = Kb[n]
        keep = np.flatnonzero([o in inP4 for o in orb])
        F, g = schur_dense(K, keep); g4 = min(g4, g)
        info['F4'] = max(info.get('F4', 0), float(np.abs(F[0]).max(initial=0)))
        info['F5'] = max(info.get('F5', 0), float(np.abs(F[1]).max(initial=0)))
        Fb[n] = (orb[keep], F)
    info['gap2'] = g2; info['gap4'] = g4
    return red, Fb


def heff_K(L, q, extra, order, basis):
    info = {}
    red, F0 = hier_K(L, q, extra, order, 0., basis, info)
    _, F1 = hier_K(L, q, extra, order, 1., basis, {})
    hK = {}
    for n in range(L):
        orb, f0 = F0[n]; orb1, f1 = F1[n]
        assert (orb == orb1).all()
        A = f0[2:]; B = [-(f1[j] - f0[j]) for j in range(2, len(f0))]
        d = A[0].shape[0]; I = np.eye(d)
        info['B0-1'] = max(info.get('B0-1', 0), float(np.abs(B[0] - I).max(initial=0)))
        Y = [I]
        if len(B) > 1: Y.append(-B[1] / 2)
        if len(B) > 2: Y.append(-(B[2] + Y[1] @ B[1] + B[1] @ Y[1] + Y[1] @ Y[1]) / 2)
        h = []
        for mm in range(len(A)):
            s = np.zeros((d, d), complex)
            for i in range(mm + 1):
                for j in range(mm + 1 - i):
                    s += Y[i] @ A[j] @ Y[mm - i - j]
            h.append(s)
        hK[n] = (orb, h)
    return red, hK, info


def realspace(red, hK, nmax, j):
    """dense real-space matrix of order-(6+j) H_eff on P4 states with N <= nmax."""
    L = red.L
    orbs = sorted({o for n in hK for o in hK[n][0] if red.N[o] <= nmax})
    words, wo, wl = [], [], []
    for o in orbs:
        r = int(red.reps[o]); s = r
        for l in range(red.per[o]):
            words.append(s); wo.append(o); wl.append(l)
            s = ((s << 1) | (s >> (L - 1))) & ((1 << L) - 1)
    words = np.array(words); wo = np.array(wo); wl = np.array(wl)
    # h_l(r', r) = (1/p') sum_{n comp p'} e^{-2pi i n l/L} M_n(r', r) sqrt(p'/p)
    hl = {}
    for n in range(L):
        orb, h = hK[n]; M = h[j]; pos = {o: i for i, o in enumerate(orb)}
        for a in orbs:
            if a not in pos: continue
            for b in orbs:
                if b not in pos: continue
                v = M[pos[a], pos[b]]
                if abs(v) < 1e-14: continue
                pa, pb = red.per[a], red.per[b]
                arr = hl.setdefault((a, b), np.zeros(pa, complex))
                ls = np.arange(pa)
                arr += np.exp(-2j * np.pi * n * ls / L) * v * np.sqrt(pa / pb) / pa
    D = np.zeros((len(words), len(words)), complex)
    for jj in range(len(words)):
        for ii in range(len(words)):
            arr = hl.get((wo[ii], wo[jj]))
            if arr is None: continue
            D[ii, jj] = arr[(wl[ii] - wl[jj]) % red.per[wo[ii]]]
    assert np.abs(D.imag).max(initial=0) < 1e-9, np.abs(D.imag).max()
    order = np.argsort(words)
    return words[order], D.real[np.ix_(order, order)]


def win(lo, hi, ins, outs, amp):
    offs = tuple(range(lo, hi + 1))
    return (offs, tuple(int(o in ins) for o in offs), tuple(int(o in outs) for o in offs), amp)


def specs(a=1.0, b=1.0, v=1.0):
    heavy = {3: [win(-2, 5, [0, 5], [-2, -1, 0, 1, 2], a), win(-3, 4, [-2, -1, 0, 1, 2], [-3, 4], a)]}
    swap = {5: [win(-1, 6, [0, 6], [-1, 2, 5], b), win(-2, 5, [-2, 4], [-1, 2, 5], b)]}   # K8
    dv = {5: -16 / 3, 6: -20 / 3, 7: -2.0}
    diag = {6: [win(0, g, [0, g], [0, g], v * x / 2) for g, x in dv.items()]}
    return heavy, swap, diag


def merge(*ds):
    out = {}
    for d in ds:
        for k, v in d.items(): out.setdefault(k, []).extend(v)
    return out


if __name__ == '__main__':
    L = int(sys.argv[1]); NCAP = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    NEXT = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    order = int(os.environ.get('ORDER', 7))
    cases_req = os.environ.get('CASES', 'base,heavy,swap,diag,all').split(',')
    q, m = 1, 4
    t0 = time.time()
    basis = make_basis(L, NCAP)
    print('L', L, 'NCAP', NCAP, 'basis', len(basis), flush=True)
    heavy, swap, diag = specs()
    allc = dict(base={}, heavy=heavy, swap=swap, diag=diag, all=merge(heavy, swap, diag))
    H = {}
    for name in cases_req:
        red, hK, info = heff_K(L, q, allc[name], order, basis)
        mats = [realspace(red, hK, NEXT, j) for j in range(order - 5)]
        w0 = mats[0][0]
        H[name] = (w0, [x[1] for x in mats])
        print(name, {k: (round(v, 6) if isinstance(v, float) else v) for k, v in info.items()}, round(time.time() - t0, 1), flush=True)
    w0 = H['base'][0]
    out = dict(L=L, NCAP=NCAP, NEXT=NEXT, order=order)
    for j in range(order - 5):
        k = 6 + j; out[k] = {}
        for name in cases_req:
            if name == 'base': continue
            assert (H[name][0] == w0).all()
            D = H[name][1][j] - H['base'][1][j]
            out[k][name] = dict(cls=summarize(classify(w0, D, L, m, Nmax=NEXT)),
                                irr8=irr_summary(irreducible(w0, D, L, m, 8, Nmax=NEXT)))
        if all(c in cases_req for c in ('heavy', 'swap', 'diag', 'all')):
            X = H['all'][1][j] - H['heavy'][1][j] - H['swap'][1][j] - H['diag'][1][j] + 2 * H['base'][1][j]
            out[k]['cross'] = dict(max=float(np.abs(X).max()), irr8=irr_summary(irreducible(w0, X, L, m, 8, Nmax=NEXT)))
        print('=== order', k, flush=True)
        for name, d in out[k].items():
            print('  [%s]' % name, flush=True)
            if 'max' in d: print('    cross max', d['max'])
            for c, vv in d.get('cls', {}).items():
                print('    ', c, 'n', vv['n'], 'max', round(float(vv['max']), 4), 'ex', vv['example'], flush=True)
            print('     IRR8:', {c: (x['n'], round(x['max'], 4), x['ex']) for c, x in d['irr8'].items()}, flush=True)
    # store the full eps^6 'all' and 'base' matrices for the composition check
    np.savez_compressed(os.path.join(HERE, f'k8_L{L}_eps6.npz'), words=w0,
                        **{f'{nm}_{6 + j}': H[nm][1][j] for nm in H for j in range(order - 5)})
    out['time'] = time.time() - t0
    json.dump(out, open(os.path.join(HERE, f'k8_L{L}_N{NEXT}.json'), 'w'), default=str, indent=1)
    print('time', out['time'])
