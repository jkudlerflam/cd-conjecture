"""Ring ED of the SU(n) t-J chain (candidates/r4_hier_tJ.py; n = 2, 3 at d = n + 1 states used) in a fixed label
content.  N odd => fermionic and bosonic rings coincide (boundary hop sign (-1)^(N-1) = +1; exchange signless).
Outputs: E0, the low levels with momenta, ring chord entanglement fit, Casimir-type quantities.
usage: python ed_tJ.py n L N1,N2[,N3] J [J ...]"""
import os, sys, json, time
from common import *
import itertools
import scipy.sparse as sp, scipy.sparse.linalg as sla
from math import factorial


def basis(L, counts):
    """all strings over {0..n} (0 = hole) with given label counts; returns sorted int64 codes (base n+1)."""
    n = len(counts); b = n + 1
    N = sum(counts)
    out = []
    # positions of particles, then label orderings
    labels = []
    for a, c in enumerate(counts):
        labels += [a + 1] * c
    perms = sorted(set(itertools.permutations(labels)))
    pw = b ** np.arange(L)
    for pos in itertools.combinations(range(L), N):
        pos = np.array(pos)
        for p in perms:
            out.append(int((np.array(p) * pw[pos]).sum()))
    return np.array(sorted(out), np.int64)


def digits(codes, L, b):
    D = np.empty((len(codes), L), np.int64); x = codes.copy()
    for j in range(L):
        D[:, j] = x % b; x //= b
    return D


def hamiltonian(L, counts, J, t=1.0, fermi=True):
    n = len(counts); b = n + 1
    codes = basis(L, counts); D = digits(codes, L, b); pw = b ** np.arange(L)
    M = len(codes)
    rows, cols, vals = [], [], []
    diag = np.zeros(M)
    N = sum(counts)
    for j in range(L):
        k = (j + 1) % L
        a, c = D[:, j], D[:, k]
        tb = t * ((-1) ** (N - 1) if (fermi and j == L - 1) else 1)
        # hopping: one occupied, other empty
        m = (a == 0) & (c > 0)
        new = codes[m] - c[m] * pw[k] + c[m] * pw[j]
        rows.append(np.searchsorted(codes, new)); cols.append(np.nonzero(m)[0]); vals.append(-tb * np.ones(m.sum()))
        m = (a > 0) & (c == 0)
        new = codes[m] - a[m] * pw[j] + a[m] * pw[k]
        rows.append(np.searchsorted(codes, new)); cols.append(np.nonzero(m)[0]); vals.append(-tb * np.ones(m.sum()))
        # exchange J (P - 1) on occupied pairs
        m = (a > 0) & (c > 0)
        diag[m] -= J
        m2 = m & (a != c)
        new = codes[m2] + (c[m2] - a[m2]) * pw[j] + (a[m2] - c[m2]) * pw[k]
        rows.append(np.searchsorted(codes, new)); cols.append(np.nonzero(m2)[0]); vals.append(J * np.ones(m2.sum()))
        m3 = m & (a == c)
        diag[m3] += J
    H = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(M, M))
    H = H + sp.diags(diag)
    # translation map
    Tcodes = np.zeros(M, np.int64)
    for j in range(L):
        Tcodes += D[:, j] * pw[(j + 1) % L]
    Tidx = np.searchsorted(codes, Tcodes)
    return H, codes, D, Tidx


def ent(psi, D, L, ells, b):
    """entanglement of block [0, l) for a sector state given as amplitudes on configs D."""
    out = []
    pw = b ** np.arange(L)
    for l in ells:
        left = (D[:, :l] * pw[:l]).sum(1); right = (D[:, l:] * pw[:L - l]).sum(1)
        # group by left charge content
        nleft = np.stack([(D[:, :l] == a).sum(1) for a in range(1, b)], 1)
        key = np.unique(nleft, axis=0, return_inverse=True)[1].ravel()
        S = 0.0
        for g in np.unique(key):
            sel = key == g
            lu, li = np.unique(left[sel], return_inverse=True); ru, ri = np.unique(right[sel], return_inverse=True)
            Mx = np.zeros((len(lu), len(ru))); Mx[li, ri] = psi[sel]
            s = np.linalg.svd(Mx, compute_uv=False) ** 2; s = s[s > 1e-15]
            S -= (s * np.log(s)).sum()
        out.append(S)
    return np.array(out)


if __name__ == '__main__':
    n = int(sys.argv[1]); L = int(sys.argv[2]); counts = [int(x) for x in sys.argv[3].split(',')]
    for J in [float(x) for x in sys.argv[4:]]:
        t0 = time.time()
        H, codes, D, Tidx = hamiltonian(L, counts, J)
        nev = int(os.environ.get("NEV", 12))
        w, V = sla.eigsh(H, k=nev, which='SA', tol=1e-11)
        o = np.argsort(w); w = w[o]; V = V[:, o]
        # momenta: <v|T|v> for (near-)nondegenerate levels; report modulus/phase
        ks = []
        for i in range(nev):
            v = V[:, i]; Tv = np.zeros_like(v); Tv[Tidx] = v
            z = np.vdot(v, Tv); ks.append([round(float(abs(z)), 3), round(float(np.angle(z) * L / (2 * np.pi)), 2)])
        ells = np.arange(1, L // 2 + 1)
        S = ent(V[:, 0], D, L, ells, n + 1)
        x = np.log(L / np.pi * np.sin(np.pi * ells / L)); sel = ells >= 2
        c = 3 * np.polyfit(x[sel], S[sel], 1)[0]
        print(json.dumps(dict(n=n, L=L, counts=counts, J=J, dim=len(codes), E=w.tolist(), k=ks, S=S.tolist(),
                              c_chord=c, t=time.time() - t0)), flush=True)
