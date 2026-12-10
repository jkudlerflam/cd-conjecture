"""Independent re-implementation (reviewer) of the qubit compiler of PROOF.md.
Builds H_L = sum_i [K - (l-1)K C_i - K C_i C_{i+l} + C_iC_{i+l}(h-lam)_i] from scratch,
then checks: Hermiticity, one-qubit translation invariance, [H,C_j]=0, legal spectrum =
l copies of the parent, illegal floor >= E0+K, the l∤L floor of Theorem 3, and that the
construction fails for an overlapping code."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, itertools, json, sys, time

def bits(L):
    s = np.arange(2**L, dtype=np.int64)
    return np.array([(s >> (L-1-q)) & 1 for q in range(L)]).T   # row s, column = qubit q

def build(h, code, L, K):
    d, l = len(code), len(code[0]); B = bits(L); dim = 2**L
    words = [tuple(int(c) for c in w) for w in code]
    lab = {w: a for a, w in enumerate(words)}
    W = np.full((dim, L), -1)
    for i in range(L):
        cols = [(i+t) % L for t in range(l)]
        keys = B[:, cols]
        for a, w in enumerate(words):
            W[np.all(keys == np.array(w), axis=1), i] = a
    C = (W >= 0)
    lam = np.linalg.eigvalsh(h).max(); g = h - lam*np.eye(d*d)
    diag = L*K - (l-1)*K*C.sum(1) - K*sum(C[:, i] & C[:, (i+l) % L] for i in range(L))
    rows, cols, vals = [], [], []
    pw = 1 << np.arange(L-1, -1, -1, dtype=np.int64)
    for i in range(L):
        j = (i+l) % L
        if L < 2*l: raise ValueError("needs L >= 2l")
        sel = np.where(C[:, i] & C[:, j])[0]
        for s in sel:
            a, b = W[s, i], W[s, j]
            for a2 in range(d):
                for b2 in range(d):
                    amp = g[a2*d+b2, a*d+b]
                    if amp == 0: continue
                    nb = B[s].copy()
                    for t in range(l):
                        nb[(i+t) % L] = words[a2][t]; nb[(j+t) % L] = words[b2][t]
                    rows.append(int(nb @ pw)); cols.append(s); vals.append(amp)
    H = sp.csr_matrix((vals, (rows, cols)), shape=(dim, dim), dtype=complex) + sp.diags(diag.astype(complex))
    return H, C, W, lam

def parent(h, d, N):
    g = h - np.linalg.eigvalsh(h).max()*np.eye(d*d)
    H = np.zeros((d**N, d**N), complex)
    for k in range(N):
        # bond (k, k+1 mod N) via permutation of tensor legs
        op = g.reshape(d, d, d, d)
        T = np.eye(d**N, dtype=complex).reshape([d]*N + [d**N])
        k2 = (k+1) % N
        T2 = np.tensordot(op, T, axes=([2, 3], [k, k2]))   # new legs 0,1 = sites k,k2
        rest = [x for x in range(N) if x not in (k, k2)]
        order = [None]*N; order[k] = 0; order[k2] = 1
        for n_, x in enumerate(rest): order[x] = 2+n_
        T2 = np.transpose(T2, order + [N])
        H += T2.reshape(d**N, d**N)
    return np.linalg.eigvalsh(H)

def transl(L):
    s = np.arange(2**L, dtype=np.int64)
    t = ((s >> 1) | ((s & 1) << (L-1)))      # cyclic shift by one qubit
    return sp.csr_matrix((np.ones(2**L), (t, s)), shape=(2**L, 2**L))

def lowest(M, k=3):
    if M.shape[0] <= 2000: return np.linalg.eigvalsh(M.toarray())[:k]
    return np.sort(sla.eigsh(M, k=k, which='SA', tol=1e-12)[0])

def run(name, h, code, L, K, out):
    t0 = time.time(); d, l = len(code), len(code[0])
    H, C, W, lam = build(h, code, L, K)
    T = transl(L)
    r = dict(case=name, d=d, l=l, L=L, K=K)
    r['herm'] = float(abs(H - H.conj().T).max())
    r['transl'] = float(abs(T @ H @ T.T - H).max())
    r['commute_C'] = float(max(abs(H @ sp.diags(C[:, j].astype(float)) - sp.diags(C[:, j].astype(float)) @ H).max() for j in range(L)))
    legal = np.zeros(2**L, bool)
    if L % l == 0:
        N = L//l
        for a in range(l): legal |= np.all(C[:, [(a+k*l) % L for k in range(N)]], axis=1)
        r['legal_dim'] = int(legal.sum()); r['pred'] = l*d**N
        ep = parent(h, d, N); E0 = ep.min()
        evl = np.linalg.eigvalsh(H[legal][:, legal].toarray())
        # FIX (reviewer): if alignments overlap (non-cross-bifix-free code) legal_dim != pred and the
        # original elementwise comparison crashed; record the mismatch instead.
        if len(evl) == l*len(ep):
            r['legal_vs_parent'] = float(abs(np.sort(evl) - np.sort(np.repeat(ep, l))).max())
        else:
            r['legal_vs_parent'] = float('inf')
        r['coupling'] = float(abs(H[legal][:, ~legal]).max()) if (~legal).any() else 0.0
        r['illegal_floor_minus_E0_minus_K'] = float(lowest(H[~legal][:, ~legal])[0] - E0 - K)
        # momentum: T^l restricted to alignment 0 must equal parent translation; check full spectrum of H commuting with T done above
    else:
        N = L//l
        e = lowest(H)[0]
        # open-chain ground energy of N parent sites (shifted bond)
        g = h - lam*np.eye(d*d); Ho = np.zeros((d**N, d**N), complex)
        for k in range(N-1):
            Ho += np.kron(np.kron(np.eye(d**k), g), np.eye(d**(N-k-2)))
        Eo = np.linalg.eigvalsh(Ho).min() if N >= 2 else 0.0
        r['E0_minus_K_minus_Eopen'] = float(e - K - Eo)
    tol = 1e-8
    checks = dict(herm=r['herm'] < tol, transl=r['transl'] < tol, lemma3_commute=r['commute_C'] < tol)
    if L % l == 0:
        checks.update(legal_dim=r['legal_dim'] == r['pred'], legal_spectrum=r['legal_vs_parent'] < tol,
                      no_coupling=r['coupling'] < tol, illegal_floor=r['illegal_floor_minus_E0_minus_K'] > -tol)
    else:
        checks.update(thm3_floor=r['E0_minus_K_minus_Eopen'] > -tol)
    r['checks'] = checks; r['all_pass'] = all(checks.values())
    r['sec'] = round(time.time()-t0, 1); print(json.dumps(r), flush=True); out.append(r)

if __name__ == '__main__':
    rng = np.random.default_rng(7); out = []
    def rh(d):
        A = rng.normal(size=(d*d, d*d)) + 1j*rng.normal(size=(d*d, d*d)); return (A+A.conj().T)/2
    X = np.array([[0, 1], [1, 0]]); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1., -1])
    heis = np.kron(X, X)+np.kron(Y, Y)+np.kron(Z, Z)
    fib5 = ['00011', '01011']                     # Lemma 4 code, l=5
    fib6 = ['000011', '001011', '010011']        # Lemma 4 code, l=6
    for L in (10, 15, 20):
        run('Heisenberg AF d=2, Lemma-4 code', heis, fib5, L, 0.3, out)
    run('random d=2', rh(2), fib5, 15, 1.0, out)
    run('zero bond (tightness)', np.zeros((4, 4)), fib5, 15, 0.7, out)
    run('rank-one -|psi><psi| d=2', -np.outer(v := rng.normal(size=4)+0j, v.conj()), fib5, 15, 0.2, out)
    run('random d=3', rh(3), fib6, 12, 0.4, out)
    run('random d=3', rh(3), fib6, 18, 0.4, out)
    for L in (11, 12, 13, 14, 16, 17):
        run('l∤L, random d=2', rh(2), fib5, L, 0.5, out)
    # negative control: self-overlapping word (01010 has border 010) -> occurrences overlap
    # FIX (reviewer): the original single negative case (random h, K=0.5, L=15) fails only Lemma 3
    # ([H,C_j]!=0) and passes every spectral claim, so it is a weak control.  Run several codes/bonds/K/L.
    rng_neg = np.random.default_rng(3)
    def rhn(d):
        A = rng_neg.normal(size=(d*d, d*d)) + 1j*rng_neg.normal(size=(d*d, d*d)); return (A+A.conj().T)/2
    run('NEGATIVE: overlapping code', rh(2), ['01010', '00011'], 15, 0.5, out)
    for code in (['01010', '00011'], ['00100', '01011'], ['01101', '00011'], ['0101', '0011']):
        for hn, hname in ((rhn(2), 'random'), (heis, 'Heisenberg')):
            for L in (2*len(code[0]), 3*len(code[0]), 4*len(code[0])):
                if L > 16: continue
                for K in (0.01, 0.5):
                    try:
                        run('NEGATIVE %s %s' % (','.join(code), hname), hn, code, L, K, out)
                    except Exception as e:
                        print('neg control error', code, L, K, e); out.append(dict(case='NEGATIVE error', code=code, L=L, K=K, err=str(e)))
    pos = [r for r in out if 'NEGATIVE' not in r['case']]; neg = [r for r in out if 'NEGATIVE' in r['case'] and 'checks' in r]
    summ = dict(positive_all_pass=all(r['all_pass'] for r in pos), n_pos=len(pos), n_neg=len(neg),
                neg_failing=sum(not r['all_pass'] for r in neg),
                neg_fail_counts={k: sum(not r['checks'][k] for r in neg if k in r['checks']) for k in neg[0]['checks']} if neg else {},
                neg_spectral_claim_fails=sum(any(not r['checks'].get(k, True) for k in ('legal_dim', 'legal_spectrum', 'no_coupling', 'illegal_floor')) for r in neg))
    print(json.dumps(summ))
    json.dump(dict(summary=summ, runs=out), open(sys.argv[1], 'w'), indent=1)
