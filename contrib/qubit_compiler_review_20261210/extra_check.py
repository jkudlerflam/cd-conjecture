"""Reviewer extensions to indep_check.py: momentum, gap tightness, l∤L spectrum, N=2 edge, entanglement.
Uses the reviewer's own builder (indep_check.build), never the author's check_compiler.py.
Usage: python3 -I contrib/qubit_compiler_review_20261210/extra_check.py extra_out.json"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, scipy.sparse as sp, json, time, itertools
from indep_check import build, transl

LOG2 = np.log(2)
X = np.array([[0, 1], [1, 0]]); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1., -1])
HEIS = (np.kron(X, X)+np.kron(Y, Y)+np.kron(Z, Z)).astype(complex)
SING = np.array([0, 1, -1, 0])/np.sqrt(2)
FRUST = -np.outer(SING, SING).astype(complex)        # -|singlet><singlet|: cannot be satisfied on every bond

def lemma4(l):
    return ['0'+''.join(x)+'011' for x in itertools.product('01', repeat=l-4) if '11' not in ''.join(x)]

def rand_h(rng, d):
    A = rng.normal(size=(d*d, d*d))+1j*rng.normal(size=(d*d, d*d)); return (A+A.conj().T)/2

def shifted(h):
    d2 = h.shape[0]; return h - np.linalg.eigvalsh(h).max()*np.eye(d2)

def parent_H(h, d, N, ring=True):
    """Dense parent H (bond shifted by lambda_max) on N sites, site 0 = most significant digit."""
    g = shifted(h); D = d**N
    digs = np.array([[(s // d**(N-1-k)) % d for k in range(N)] for s in range(D)])
    pw = d**np.arange(N-1, -1, -1)
    H = np.zeros((D, D), complex)
    bonds = [(k, (k+1) % N) for k in range(N if ring else N-1)]
    for (k, k2) in bonds:
        for s in range(D):
            a, b = digs[s, k], digs[s, k2]
            for a2 in range(d):
                for b2 in range(d):
                    amp = g[a2*d+b2, a*d+b]
                    if amp == 0: continue
                    t = digs[s].copy(); t[k] = a2; t[k2] = b2
                    H[t @ pw, s] += amp
    return H

def parent_T(d, N):
    """content of site k -> site k+1 (same convention as qubit transl: qubit q -> q+1)."""
    D = d**N; pw = d**np.arange(N-1, -1, -1); T = np.zeros((D, D))
    for s in range(D):
        digs = [(s // d**(N-1-k)) % d for k in range(N)]
        new = [digs[(k-1) % N] for k in range(N)]
        T[int(np.dot(new, pw)), s] = 1
    return T

def embed_index(code, N, a=0):
    """qubit basis index of E_a|a_1..a_N> for every parent basis index."""
    d, l = len(code), len(code[0]); L = l*N; out = []
    for s in range(d**N):
        digs = [(s // d**(N-1-k)) % d for k in range(N)]
        bitsq = ''.join(code[x] for x in digs)
        bitsq = bitsq[-a:]+bitsq[:-a] if a else bitsq       # shift right by a qubits
        out.append(int(bitsq, 2))
    return np.array(out)

def pattern_blocks(h, code, L):
    """Exact spectrum per occurrence pattern. Returns list of (P, nocc, data eigenvalues) per pattern."""
    l = len(code[0])
    Hd, C, W, lam = build(h, code, L, 0.0)          # K=0: data part only
    P = L - (l-1)*C.sum(1) - sum(C[:, i] & C[:, (i+l) % L] for i in range(L))
    key = (C.astype(np.int64) << np.arange(L, dtype=np.int64)).sum(1)
    hasbond = np.zeros(2**L, bool)
    for i in range(L): hasbond |= C[:, i] & C[:, (i+l) % L]
    order = np.argsort(key, kind='stable'); ks = key[order]
    cuts = np.flatnonzero(np.diff(ks))+1; groups = np.split(order, cuts)
    Hd = Hd.tocsr(); res = []
    for idx in groups:
        p = int(P[idx[0]]); n = int(C[idx[0]].sum())
        if hasbond[idx[0]]:
            ev = np.linalg.eigvalsh(Hd[idx][:, idx].toarray())
        else:
            ev = np.zeros(len(idx))
        res.append((p, n, ev))
    return res

# ---------------------------------------------------------------- (a) momentum
def momentum(h, code, N, name):
    d, l = len(code), len(code[0]); L = l*N
    H, C, W, lam = build(h, code, L, 0.37)
    T = transl(L).tocsr()
    Hp = parent_H(h, d, N); Tp = parent_T(d, N)
    idx = [embed_index(code, N, a) for a in range(l)]
    E0 = sp.csr_matrix((np.ones(d**N), (idx[0], np.arange(d**N))), shape=(2**L, d**N))
    r = dict(case=name, d=d, l=l, L=L, N=N)
    r['HE_minus_EHpar'] = float(abs(H @ E0 - E0 @ sp.csr_matrix(Hp)).max())
    Tl = T**l
    r['T^l E0 - E0 Tpar'] = float(abs(Tl @ E0 - E0 @ sp.csr_matrix(Tp)).max())
    E1 = sp.csr_matrix((np.ones(d**N), (idx[1], np.arange(d**N))), shape=(2**L, d**N))
    r['T E0 - E1 (T maps V0->V1)'] = float(abs(T @ E0 - E1).max())
    r['Tpar^N=1'] = bool(np.allclose(np.linalg.matrix_power(Tp, N), np.eye(d**N)))
    # joint (E, k) for parent: diagonalize Hp + eps*(Tp+Tp^dag) per Tp-eigenspace
    def joint(Hm, Tm, n):
        """(E, q) pairs with Tm psi = e^{iq} psi, via projectors P_q = (1/n) sum_k e^{-iqk} Tm^k (Tm^n = 1)."""
        pows = [np.eye(len(Tm))]
        for _ in range(n-1): pows.append(Tm @ pows[-1])
        assert np.allclose(Tm @ pows[-1], np.eye(len(Tm)))
        out = []
        for j in range(n):
            q = 2*np.pi*j/n
            Pq = sum(np.exp(-1j*q*k)*pows[k] for k in range(n))/n
            w, U = np.linalg.eigh((Pq+Pq.conj().T)/2); Q = U[:, w > 0.5]
            if Q.shape[1] == 0: continue
            out += [(float(e), float(q)) for e in np.linalg.eigvalsh(Q.conj().T @ Hm @ Q)]
        return out
    par = joint(Hp, Tp, N)
    legal = np.concatenate(idx); legal.sort()
    Hl = H[legal][:, legal].toarray(); Tll = T[legal][:, legal].toarray()
    qub = joint(Hl, Tll, L)
    # predicted: each parent (E,k) -> l states (E, (k+2 pi m)/l) wrapped to (-pi,pi]
    pred = []
    for e, k in par:
        for m in range(l):
            pred.append((e, float((k+2*np.pi*m)/l)))
    def canon(lst):
        def wq(q):
            q = float(np.mod(q, 2*np.pi)); return 0.0 if q > 2*np.pi-1e-6 else round(q, 6)
        return sorted((round(e, 6), wq(q)) for e, q in lst)
    a_, b_ = canon(qub), canon(pred)
    r['n_states'] = len(a_)
    r['momenta_match'] = bool(len(a_) == len(b_) and all(abs(x[0]-y[0]) < 1e-5 and abs(x[1]-y[1]) < 1e-5 for x, y in zip(a_, b_)))
    gs = min(par)[0]
    r['parent_GS_(E,k)'] = [x for x in canon(par) if abs(x[0]-gs) < 1e-6]
    r['qubit_GS_(E,q)'] = [x for x in a_ if abs(x[0]-round(gs, 6)) < 1e-5]
    return r

# ---------------------------------------------------------------- (b) gap tightness
def tightness(h, code, L, name, Ks):
    d, l = len(code), len(code[0]); N = L//l
    blocks = pattern_blocks(h, code, L)
    E0 = np.linalg.eigvalsh(parent_H(h, d, N)).min()
    ill = [(p, ev.min()) for p, n, ev in blocks if p > 0]
    leg = [(p, ev.min()) for p, n, ev in blocks if p == 0]
    r = dict(case=name, d=d, l=l, L=L, N=N, E0_parent=float(E0), n_patterns=len(blocks),
             legal_min=float(min(m for p, m in leg)), min_P_illegal=int(min(p for p, m in ill)))
    Eo = np.linalg.eigvalsh(parent_H(h, d, N-1, ring=False)).min() if N-1 >= 2 else 0.0
    r['E0_open(N-1)'] = float(Eo)
    scan = []
    for K in Ks:
        emin = min(K*p+m for p, m in ill)
        pmin = [p for p, m in ill if abs(K*p+m-emin) < 1e-9]
        scan.append(dict(K=float(K), min_illegal_minus_E0_minus_K=float(emin-E0-K),
                         min_illegal_minus_E0_minus_lp1K=float(emin-E0-(l+1)*K),
                         sharper_bound_Eopen=float(emin-(l+1)*K-Eo), P_at_min=sorted(set(pmin))))
    r['scan'] = scan
    r['min_over_K_of_(Eill-E0-K)'] = min(s['min_illegal_minus_E0_minus_K'] for s in scan)
    r['min_over_K_of_(Eill-E0-K)/K'] = min(s['min_illegal_minus_E0_minus_K']/s['K'] for s in scan)
    r['min_over_K_of_(Eill-E0-(l+1)K)'] = min(s['min_illegal_minus_E0_minus_lp1K'] for s in scan)
    r['min_over_K_of_(Eill-(l+1)K-Eopen(N-1))'] = min(s['sharper_bound_Eopen'] for s in scan)
    return r

# ---------------------------------------------------------------- (c) l∤L
def nondiv(h, code, L, name, K):
    d, l = len(code), len(code[0]); n = L//l; rr = L % l
    blocks = pattern_blocks(h, code, L)
    ev = np.sort(np.concatenate([K*p+e for p, n_, e in blocks]))
    lev, cnt = np.unique(np.round(ev, 8), return_counts=True)
    Eo_spec = np.linalg.eigvalsh(parent_H(h, d, n, ring=False)) if n >= 2 else np.zeros(d)
    Eo = Eo_spec.min(); g_open = int(np.sum(abs(Eo_spec-Eo) < 1e-8))
    r = dict(case=name, d=d, l=l, L=L, K=K, floorLl=n, Lmodl=rr, E_gs=float(ev[0]),
             thm3_bound=float(K+Eo), pred_exact_gs=float((rr+1)*K+Eo),
             gs_deg=int(cnt[0]), pred_deg_L_2pow_r_gopen=int(L*2**rr*g_open),
             low_levels=[[float(a), int(b)] for a, b in zip(lev[:8], cnt[:8])],
             gap_to_first_excited=float(lev[1]-lev[0]) if len(lev) > 1 else None,
             frac_states_within_K_of_gs=float(np.mean(ev < ev[0]+K+1e-9)))
    return r

# ---------------------------------------------------------------- (d) N=2
def ntwo(h, code, K, name):
    from indep_check import parent
    d, l = len(code), len(code[0]); L = 2*l
    H, C, W, lam = build(h, code, L, K)
    legal = np.zeros(2**L, bool)
    for a in range(l): legal |= np.all(C[:, [a, (a+l) % L]], axis=1)
    evl = np.linalg.eigvalsh(H[legal][:, legal].toarray())
    ep = np.linalg.eigvalsh(parent_H(h, d, 2))            # ring N=2: bonds (0,1) and (1,0)
    one = np.linalg.eigvalsh(parent_H(h, d, 2, ring=False))   # single bond (wrong parent)
    blocks = pattern_blocks(h, code, L)
    ill = min(K*p+e.min() for p, n, e in blocks if p > 0)
    r = dict(case=name, d=d, l=l, L=L, K=K, legal_dim=int(legal.sum()), pred=l*d*d,
             legal_vs_ringN2=float(abs(np.sort(evl)-np.sort(np.repeat(ep, l))).max()),
             legal_vs_singlebond=float(abs(np.sort(evl)-np.sort(np.repeat(one, l))).max()),
             h_not_swap_symmetric=float(abs(h - h.reshape(d, d, d, d).transpose(1, 0, 3, 2).reshape(d*d, d*d)).max()),
             coupling=float(abs(H[legal][:, ~legal]).max()),
             illegal_min_minus_E0_minus_K=float(ill-ep.min()-K),
             commute_C=float(max(abs(H @ sp.diags(C[:, j].astype(float)) - sp.diags(C[:, j].astype(float)) @ H).max() for j in range(L))))
    return r

# ---------------------------------------------------------------- (e) entanglement
def ent(psi, n, region, local):
    t = psi.reshape([local]*n); rest = [x for x in range(n) if x not in region]
    M = np.transpose(t, list(region)+rest).reshape(local**len(region), -1)
    if M.shape[0] > M.shape[1]: M = M.T
    rho = M @ M.conj().T; w = np.linalg.eigvalsh(rho); w = w[w > 1e-14]
    return float(-(w*np.log2(w)).sum())

def entanglement(h, code, N, name):
    d, l = len(code), len(code[0]); L = l*N
    H, C, W, lam = build(h, code, L, 0.5)
    i0 = embed_index(code, N, 0); order = np.argsort(i0); i0s = i0[order]
    Hb = H[i0s][:, i0s].toarray(); e, V = np.linalg.eigh(Hb)
    deg = int(np.sum(abs(e-e[0]) < 1e-8))
    psi = np.zeros(2**L, complex); psi[i0s] = V[:, 0]
    Hp = parent_H(h, d, N); ep, Vp = np.linalg.eigh(Hp); phi = Vp[:, 0]
    # same state? (E_0 phi == psi up to phase) only meaningful if nondegenerate
    psi_from_parent = np.zeros(2**L, complex); psi_from_parent[i0] = phi
    r = dict(case=name, d=d, l=l, L=L, N=N, gs_deg_in_V0=deg, E_V0=float(e[0]), E_par=float(ep[0]),
             overlap_qubitGS_with_E0phi=float(abs(np.vdot(psi_from_parent, psi))))
    psi = psi_from_parent                        # use the exact image of the parent GS
    Sp = {}
    for m in range(0, N+1):
        Sp[m] = ent(phi, N, list(range(m)), d) if 0 < m < N else 0.0
    rows = []; worst = 0.0; worst_row = None; aligned_err = 0.0
    for m in range(1, L):
        for s in range(l):                       # start offset within block (translation by l is a symmetry of V0 GS)
            reg = [(s+t) % L for t in range(m)]
            S = ent(psi, L, reg, 2)
            # parent interval: blocks fully inside [s, s+m)
            kstart = -(-s//l); kend = (s+m)//l
            nb = max(0, kend-kstart)
            dev = S - Sp[nb]
            if s == 0 and m % l == 0: aligned_err = max(aligned_err, abs(dev))
            if abs(dev) > worst: worst = abs(dev); worst_row = dict(start=s, length=m, S=S, S_parent=Sp[nb], parent_blocks=nb)
            if m == L//2 or (m in (l*(N//2), l*(N//2)+1, l*(N//2)-1)):
                rows.append(dict(start=s, length=m, S_bits=S, parent_blocks_inside=nb, S_parent_bits=Sp[nb]))
    r['half_ring_and_nearby_cuts'] = rows
    r['parent_interval_entropies_bits'] = Sp
    r['max_aligned_deviation_bits'] = aligned_err
    r['max_|S_qubit-S_parent(inner blocks)|_bits'] = worst; r['worst'] = worst_row
    r['bound_2l_bits'] = 2*l; r['bound_2(l-1)_bits'] = 2*(l-1)
    r['within_2l'] = bool(worst <= 2*l+1e-9); r['within_2(l-1)'] = bool(worst <= 2*(l-1)+1e-9)
    return r

if __name__ == '__main__':
    rng = np.random.default_rng(11); res = {}; t0 = time.time()
    f5, f6, f7 = lemma4(5), lemma4(6), lemma4(7)
    h2, h3, h5 = rand_h(rng, 2), rand_h(rng, 3), rand_h(rng, 5)
    res['a_momentum'] = [momentum(HEIS, f5, 3, 'Heisenberg l=5 N=3'), momentum(HEIS, f5, 4, 'Heisenberg l=5 N=4'),
                         momentum(h2, f5, 3, 'random d=2 l=5 N=3'), momentum(h3, f6, 3, 'random d=3 l=6 N=3'),
                         momentum(h2, f5, 2, 'random d=2 l=5 N=2')]
    print('a done', time.time()-t0, flush=True)
    Ks = list(np.round(np.geomspace(0.01, 5, 16), 4))
    bonds2 = [('zero', np.zeros((4, 4), complex)), ('Heisenberg', HEIS), ('random', h2), ('frustrated -|singlet><singlet|', FRUST),
              ('ferro Heisenberg', -HEIS)]
    res['b_tightness'] = []
    for L in (10, 15, 20):
        for nm, h in bonds2:
            if L == 20 and nm not in ('zero', 'Heisenberg', 'frustrated -|singlet><singlet|'): continue
            res['b_tightness'].append(tightness(h, f5, L, '%s l=5 L=%d' % (nm, L), Ks))
            print('b', nm, L, time.time()-t0, flush=True)
    res['b_tightness'].append(tightness(h3, f6, 18, 'random d=3 l=6 L=18', Ks))
    print('b done', time.time()-t0, flush=True)
    res['c_nondiv'] = []
    for L in (11, 12, 13, 14, 16, 17, 18, 19):
        for nm, h in (('Heisenberg', HEIS), ('random', h2), ('zero', np.zeros((4, 4), complex))):
            if L >= 18 and nm == 'zero': continue
            res['c_nondiv'].append(nondiv(h, f5, L, '%s l=5 L=%d' % (nm, L), 0.5))
        print('c', L, time.time()-t0, flush=True)
    res['c_nondiv'].append(nondiv(h3, f6, 13, 'random d=3 l=6 L=13', 0.5))
    res['c_nondiv'].append(nondiv(h3, f6, 15, 'random d=3 l=6 L=15', 0.5))
    res['d_N2'] = [ntwo(h2, f5, 0.3, 'random d=2 l=5'), ntwo(HEIS, f5, 0.3, 'Heisenberg l=5'),
                   ntwo(h3, f6, 0.3, 'random d=3 l=6'), ntwo(h5, f7, 0.3, 'random d=5 l=7'),
                   ntwo(rand_h(rng, 8), lemma4(8), 0.3, 'random d=8 l=8'), ntwo(h2, f5, 0.01, 'random d=2 l=5 K=0.01')]
    print('d done', time.time()-t0, flush=True)
    res['e_entanglement'] = [entanglement(HEIS, f5, 4, 'Heisenberg l=5 N=4'), entanglement(h2, f5, 4, 'random d=2 l=5 N=4'),
                             entanglement(h3, f6, 3, 'random d=3 l=6 N=3'), entanglement(h2, f5, 3, 'random d=2 l=5 N=3')]
    print('e done', time.time()-t0, flush=True)
    json.dump(res, open(sys.argv[1], 'w'), indent=1, default=float)
