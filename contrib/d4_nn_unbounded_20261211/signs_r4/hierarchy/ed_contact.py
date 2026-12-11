"""Squeezed label chain: what happens to c_label when label-dependent CONTACTS (Gamma, lower perturbative order)
dominate label EXCHANGE (J, higher order)?  H = sum_i [ J (P_{i,i+1} - 1) + Gamma * delta(s_i, s_{i+1}) ] on a ring
of L labels with n species at fixed content (exact U(1)^{n-1}).  Gamma > 0: unlike favoured; Gamma < 0: like favoured.
J = 1; scan Gamma/J.  usage: python ed_contact.py L c1,c2[,c3] G1 G2 ..."""
import sys, json, time
from common import *
import scipy.sparse as sp, scipy.sparse.linalg as sla
from ed_tJ import ent


def msperm(counts):
    n = len(counts); L = sum(counts); out = []
    cur = []
    c = list(counts)
    def rec():
        if len(cur) == L:
            out.append(list(cur)); return
        for a in range(n):
            if c[a]:
                c[a] -= 1; cur.append(a + 1); rec(); cur.pop(); c[a] += 1
    rec()
    D = np.array(out, np.int64)
    pw = (n + 1) ** np.arange(L)
    codes = D @ pw
    o = np.argsort(codes)
    return codes[o], D[o]


def ham(counts, J, G):
    codes, D = msperm(counts); L = D.shape[1]; n = len(counts); pw = (n + 1) ** np.arange(L)
    M = len(codes); diag = np.zeros(M); rows = []; cols = []
    for j in range(L):
        k = (j + 1) % L; a, c = D[:, j], D[:, k]
        like = a == c
        diag += np.where(like, G, -J)
        m2 = ~like
        new = codes[m2] + (c[m2] - a[m2]) * pw[j] + (a[m2] - c[m2]) * pw[k]
        rows.append(np.searchsorted(codes, new)); cols.append(np.nonzero(m2)[0])
    r = np.concatenate(rows); cl = np.concatenate(cols)
    H = sp.csr_matrix((J * np.ones(len(r)), (r, cl)), shape=(M, M)) + sp.diags(diag)
    return H, D


if __name__ == '__main__':
    counts = [int(x) for x in sys.argv[2].split(',')]; L = int(sys.argv[1]); assert sum(counts) == L
    for G in [float(x) for x in sys.argv[3:]]:
        t0 = time.time()
        H, D = ham(counts, 1.0, G)
        w, V = sla.eigsh(H, k=4, which='SA', tol=1e-10); o = np.argsort(w); w = w[o]; V = V[:, o]
        ells = np.arange(1, L // 2 + 1)
        S = ent(V[:, 0], D, L, ells, len(counts) + 1)
        x = np.log(L / np.pi * np.sin(np.pi * ells / L)); sel = ells >= 2
        c = 3 * np.polyfit(x[sel], S[sel], 1)[0]
        print(json.dumps(dict(L=L, counts=counts, Gamma=G, E=w.tolist(), gapL=float((w[1] - w[0]) * L), S=S.tolist(),
                              c_chord=c, t=time.time() - t0)), flush=True)
