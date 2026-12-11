import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
"""Literal small-ring check of a SPLIT design.

H_L = sum_i Gamma_i h'(words of window i) Gamma_i + Lam * sum_j Pi_j        (one-qubit translation invariant)

Gamma: window [s, s+rd) is a legal factor at the phase of word 0 (table from enumerated concatenations);
Pi: window [j, j+rp) lies in the penalised set F (union of rewrite components with no legal factor).
Legal configurations are enumerated independently (all concatenations at all alignments), NOT read off the
penalty.  Checks: Hermiticity, legal sector invariant (no legal-illegal matrix element), legal spectrum =
l copies of the parent ring spectrum (N = L/l), zero penalty <=> legal, lowest illegal energy - E0.
Also scans Lam to find the smallest Lam (on a grid) with lowest illegal >= E0 + K.
usage: python3 check_split.py <design.json> (list of designs) ; writes check_split.json"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, json, sys, time, itertools
from split_check import legal_tables, rewrite_components, varying


def parent_ring(h, d, N):
    H = np.zeros((d ** N, d ** N), complex)
    for k in range(N):
        a, b = k, (k + 1) % N
        # permute: apply h on sites a, b
        for x in range(d ** N):
            digs = [(x // d ** (N - 1 - t)) % d for t in range(N)]
            col = digs[a] * d + digs[b]
            for row in range(d * d):
                amp = h[row, col]
                if amp == 0: continue
                nd = list(digs); nd[a], nd[b] = row // d, row % d
                y = sum(v * d ** (N - 1 - t) for t, v in enumerate(nd))
                H[y, x] += amp
    return np.linalg.eigvalsh(H)


def build(W, l, s, rd, rp, h, L):
    d = len(W); dim = 2 ** L; st = np.arange(dim, dtype=np.int64)
    B = [(st >> (L - 1 - q)) & 1 for q in range(L)]
    phi = s % l
    G = legal_tables(W, l, rd)[phi]
    comp = rewrite_components(W, l, s, s + rd, rp)
    Tany = legal_tables(W, l, rp).any(0)
    good = np.zeros(comp.max() + 1, bool); good[comp[Tany]] = True
    Fpen = ~good[comp]
    V = varying(W, l)
    key = {}
    for a, w in enumerate(W):
        key[tuple((w >> (l - 1 - q)) & 1 for q in V)] = a
    lam = np.linalg.eigvalsh(h).max(); hp = h - lam * np.eye(d * d)
    def win(i, n):
        v = np.zeros(dim, dtype=np.int64)
        for t in range(n): v = (v << 1) | B[(i + t) % L]
        return v
    pen = np.zeros(dim)
    for j in range(L): pen += Fpen[win(j, rp)]
    rows, cols, vals = [], [], []
    for i in range(L):                     # window starts at i; word 0 starts at i - s
        on = G[win(i, rd)]
        ss = st[on]
        w0 = i - s
        pos = [[(w0 + f * l + q) % L for q in V] for f in (0, 1)]
        lab = []
        for f in (0, 1):
            arr = np.full(len(ss), -1)
            bits = [((ss >> (L - 1 - p)) & 1) for p in pos[f]]
            for pat, a in key.items():
                m = np.ones(len(ss), bool)
                for b, pv in zip(bits, pat): m &= b == pv
                arr[m] = a
            assert (arr >= 0).all()
            lab.append(arr)
        clr = ss.copy()
        for f in (0, 1):
            for p in pos[f]: clr &= ~(np.int64(1) << (L - 1 - p))
        for a2 in range(d):
            for b2 in range(d):
                amp = hp[a2 * d + b2, lab[0] * d + lab[1]]
                new = clr.copy()
                for f, aa in ((0, a2), (1, b2)):
                    for p, pv in zip(pos[f], [k for k, v in key.items() if v == aa][0]):
                        if pv: new |= np.int64(1) << (L - 1 - p)
                rows.append(new); cols.append(ss); vals.append(amp)
    Hd = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(dim, dim)).tocsr()
    Hd.eliminate_zeros()
    # legal configurations, enumerated directly
    legal = np.zeros(dim, bool)
    if L % l == 0:
        N = L // l
        for seq in itertools.product(W, repeat=N):
            x = 0
            for w in seq: x = (x << l) | w
            for sh in range(l):
                y = ((x >> sh) | (x << (L - sh))) & ((1 << L) - 1)
                legal[y] = True
    return Hd, pen, legal, lam


def run(design, h, L, K, lams, rng_name=''):
    W = [int(w, 2) for w in design['W']]; l, s, rd, rp = design['l'], design['s'], design['rd'], design['rp']
    d = len(W); t0 = time.time()
    Hd, pen, legal, lam = build(W, l, s, rd, rp, h, L)
    res = dict(d=d, l=l, rd=rd, rp=rp, L=L, K=K, bond=rng_name)
    res['herm_err'] = float(abs(Hd - Hd.conj().T).max())
    res['legal_dim'] = int(legal.sum())
    res['zero_pen_iff_legal'] = bool(((pen == 0) == legal).all())
    if legal.any():
        res['legal_illegal_coupling'] = float(abs(Hd[legal][:, ~legal]).max()) if (~legal).any() else 0.0
        N = L // l; ep = parent_ring(h, d, N) - N * lam
        evl = np.linalg.eigvalsh(Hd[legal][:, legal].toarray())
        res['legal_vs_parent'] = float(np.abs(np.sort(evl) - np.sort(np.repeat(ep, l))).max())
        E0 = ep.min()
    else:
        E0 = None
        n = L // l; lam_ = np.linalg.eigvalsh(h).max(); hp = h - lam_*np.eye(d*d)
        Ho = np.zeros((d**n, d**n), complex)
        for k in range(n-1):
            Ho += np.kron(np.kron(np.eye(d**k), hp), np.eye(d**(n-k-2)))
        res['E_open_floor'] = float(np.linalg.eigvalsh(Ho).min()) if n >= 2 else 0.0
    Hi0 = Hd[~legal][:, ~legal]; pi = pen[~legal]
    gaps = {}
    for Lam in lams:
        Hi = Hi0 + sp.diags(Lam * pi)
        if Hi.shape[0] > 2500:
            e = sla.eigsh(Hi.tocsc(), k=1, which='SA', tol=1e-9)[0].min()
        else:
            e = np.linalg.eigvalsh(Hi.toarray()).min()
        gaps[Lam] = float(e - E0) if E0 is not None else float(e - res['E_open_floor'])
    res['lowest_illegal_minus_E0'] = gaps
    res['sec'] = round(time.time() - t0, 1)
    return res


if __name__ == '__main__':
    designs = json.load(open(sys.argv[1]))
    Ls = json.loads(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2] else None
    rng = np.random.default_rng(20261211); out = []
    for des in designs:
        d = len(des['W'])
        for L in (Ls or des['Ls']):
            for name, scale in (('random', 1.0), ('weak1e-3', 1e-3)):
                A = rng.normal(size=(d * d, d * d)) + 1j * rng.normal(size=(d * d, d * d)); h = scale * (A + A.conj().T) / 2
                spread = np.ptp(np.linalg.eigvalsh(h))
                lams = [round(x * spread, 6) for x in (0.0, 0.05, 0.1, 0.25, 0.5, 1, 2, 4)]
                r = run(des, h, L, 0.0, lams, name); r['spread'] = float(spread)
                print(json.dumps(r), flush=True); out.append(r)
    json.dump(out, open(sys.argv[3] if len(sys.argv) > 3 else 'check_split.json', 'w'), indent=1)
