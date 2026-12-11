"""PR8 in the label (squeezed) sector: SU(n) Heisenberg ring H = J sum_i P_{i,i+1} (P = label swap, J = 1),
the J -> 0+ label Hamiltonian of SU(n) rods / t-J (Ogata-Shiba squeezing; [recalled]).  Species self-energies
eps_a = a * D / (n-1) (linear spread D).  Labels exactly conserved -> ground state = min over ALL contents.
D_c(n, N) = largest D at which the global ground content still has all n species.
Also D_c1 = single-species depletion threshold for D applied to ONE species only (eps = (0,..,0,D)).
usage: python heis_pr8.py n N   -> data/heis_pr8.jsonl"""
import os, sys, json, time, itertools
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla


def msperms(counts):
    n = len(counts); N = sum(counts); out = []
    c = list(counts); cur = []
    def rec():
        if len(cur) == N:
            out.append(tuple(cur)); return
        for a in range(n):
            if c[a]:
                c[a] -= 1; cur.append(a); rec(); cur.pop(); c[a] += 1
    rec(); return out


def E0(counts):
    n = len(counts); N = sum(counts)
    if max(counts) == N: return float(N)        # ferromagnetic: every bond P = +1
    st = np.array(msperms(counts), np.int64)
    pw = n ** np.arange(N, dtype=np.int64)
    codes = st @ pw
    o = np.argsort(codes); codes = codes[o]; st = st[o]
    D = len(codes); diag = np.zeros(D); rows = []; cols = []
    for i in range(N):
        j = (i + 1) % N
        a, b = st[:, i], st[:, j]
        same = a == b
        diag[same] += 1.0
        m = ~same
        new = codes[m] + (b[m] - a[m]) * pw[i] + (a[m] - b[m]) * pw[j]
        rows.append(np.searchsorted(codes, new)); cols.append(np.nonzero(m)[0])
    r = np.concatenate(rows); c = np.concatenate(cols)
    H = sp.csr_matrix((np.ones(len(r)), (r, c)), shape=(D, D)) + sp.diags(diag)
    if D < 300: return float(np.linalg.eigvalsh(H.toarray())[0])
    return float(sla.eigsh(H, k=1, which='SA', tol=1e-10)[0][0])


if __name__ == '__main__':
    n, N = int(sys.argv[1]), int(sys.argv[2])
    t0 = time.time()
    conts = sorted({tuple(sorted(c, reverse=True)) for c in itertools.product(range(N + 1), repeat=n) if sum(c) == N})
    E = {c: E0(c) for c in conts}
    def gs(eps):
        best = None
        for c in E:
            for p in set(itertools.permutations(c)):
                v = E[c] + float(np.dot(eps, p))
                if best is None or v < best[0]: best = (v, p)
        return best[1]
    def thresh(epsf, hi=40.0):
        lo = 0.0
        if min(gs(epsf(hi))) > 0: return None
        for _ in range(50):
            mid = (lo + hi) / 2
            if min(gs(epsf(mid))) > 0: lo = mid
            else: hi = mid
        return lo
    lin = lambda D: np.arange(n) * D / (n - 1)
    one = lambda D: np.array([0.0] * (n - 1) + [D])
    rec = dict(n=n, N=N, E={','.join(map(str, c)): v for c, v in E.items()}, gs0=gs(np.zeros(n)),
               Dc_lin=thresh(lin), Dc_one=thresh(one), sec=time.time() - t0)
    print(json.dumps({k: v for k, v in rec.items() if k != 'E'}), flush=True)
    open('data/heis_pr8.jsonl', 'a').write(json.dumps(rec) + '\n')
