"""Score the round-6 literal candidate bonds (candidates/r6_ov_*.py) on the full ring Hilbert space (C^4)^L, i.e.
over ALL label contents at once (PR8 / PR4): global ground energy and degeneracy, local-state densities of the
global ground space, lowest gap.  Bosonic tensor-product chain (the literal d = 4 chain).
usage: python score_cands.py name L [L ...] [key=val ...]   -> data/score_cands.jsonl"""
import os, sys, json, time, importlib.util
os.environ.setdefault('OMP_NUM_THREADS', '2')
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
HERE = os.path.dirname(os.path.abspath(__file__))
CAND = os.path.join(HERE, '..', '..', 'candidates')

def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(CAND, name + '.py'))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m

def ring(h, L):
    d = 4; D = d ** L
    hs = sp.csr_matrix(h)
    H = sp.csr_matrix((D, D))
    for i in range(L - 1):
        H = H + sp.kron(sp.kron(sp.identity(d ** i), hs), sp.identity(d ** (L - i - 2)), format='csr')
    # wrap bond (L-1, 0): permute
    idx = np.arange(D).reshape([d] * L)
    perm = np.moveaxis(idx, -1, 0).reshape(-1)       # cyclic shift
    Hw = sp.kron(hs, sp.identity(d ** (L - 2)), format='csr')
    P = sp.csr_matrix((np.ones(D), (np.arange(D), perm)), shape=(D, D))
    H = H + P.T @ Hw @ P
    return H.tocsr()

if __name__ == '__main__':
    name = sys.argv[1]; Ls = [int(x) for x in sys.argv[2:] if '=' not in x]
    kw = dict(x.split('=') for x in sys.argv[2:] if '=' in x); kw = {k: float(v) for k, v in kw.items()}
    h = load(name).bond(**kw)
    for L in Ls:
        t0 = time.time(); H = ring(h, L)
        k = 8
        w, V = sla.eigsh(H, k=k, which='SA', tol=1e-9)
        o = np.argsort(w); w = w[o]; V = V[:, o]
        deg = int(np.sum(w - w[0] < 1e-6))
        dens = np.zeros(4)
        digs = (np.arange(4 ** L)[:, None] // 4 ** np.arange(L)[None, :]) % 4
        for j in range(deg):
            p = V[:, j] ** 2
            for a in range(4): dens[a] += (p * (digs == a).mean(1)).sum() / deg
        rec = dict(cand=name, kw=kw, L=L, E0=float(w[0]), e0=float(w[0] / L), levels=[float(x - w[0]) for x in w],
                   gs_deg=deg if deg < k else f'>={k}', dens=[round(float(x), 4) for x in dens], sec=time.time() - t0)
        print(json.dumps(rec), flush=True)
        open(os.path.join(HERE, 'data', 'score_cands.jsonl'), 'a').write(json.dumps(rec) + '\n')
