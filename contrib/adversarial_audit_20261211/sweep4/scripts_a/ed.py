"""[numerical] Exact diagonalization of the n=2 logical model on rings of L cells (2L modes),
fixed particle number N, fermion boundary phase (-1)^(N-1) (spin-word closing bond) unless --phi.
Grand-canonical ground state at mu=0 = min over N window. Entanglement of the first l cells.
Usage: python3 ed.py --L 4 6 8 10 --t 0 1e-4 1e-3 --out ed.json"""
import argparse, json, time
from itertools import combinations
from math import comb
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
import model as M


def terms(L, tt, phi):
    """List of (coef, creators[modes], annihilators[modes in operator order]) with
    operator = c^dag_{cr0} c^dag_{cr1} ... c_{an0} c_{an1}...  (an listed left-to-right)."""
    out = []
    mode = lambda x, i: 2 * (x % L) + i
    ph = lambda x: np.exp(1j * phi) if x >= L else 1.0  # c_{x+L} = e^{i phi} c_x
    J = np.array([[0, 1], [-1, 0]])
    for x in range(L):
        for i in range(2):
            out.append((M.U, [mode(x, i)], [mode(x, i)]))
            for j in range(2):
                if M.CHI and J[i, j]:
                    out.append((1j * M.CHI * J[i, j], [mode(x, i)], [mode(x, j)]))
                c = M.T[i, j] * ph(x + 1)
                out.append((c, [mode(x, i)], [mode(x + 1, j)]))
                out.append((np.conj(c), [mode(x + 1, j)], [mode(x, i)]))
        if tt:
            for c, (dp, i), (dq, j) in M.ONEBODY:
                f = np.conj(ph(x + dp)) * ph(x + dq)
                out.append((tt ** 2 * c * f, [mode(x + dp, i)], [mode(x + dq, j)]))
            for W, p, q, r, s in M.TWOBODY:
                f = np.conj(ph(x + p[0])) * np.conj(ph(x + q[0])) * ph(x + r[0]) * ph(x + s[0])
                out.append((tt ** 2 * W * f, [mode(x + p[0], p[1]), mode(x + q[0], q[1])],
                            [mode(x + r[0], r[1]), mode(x + s[0], s[1])]))
    return out


def basis(nm, N):
    st = np.array([sum(1 << b for b in c) for c in combinations(range(nm), N)], dtype=np.int64)
    return np.sort(st)


def popcount_below(states, m):
    return np.bitwise_count(states & ((1 << m) - 1)).astype(np.int64)


def build(L, N, tt, phi):
    nm = 2 * L
    st = basis(nm, N)
    idx = {}
    rows, cols, vals = [], [], []
    pcache = {}
    def pc(states, m):
        return popcount_below(states, m)
    for coef, cr, an in terms(L, tt, phi):
        s = st.copy()
        amp = np.full(len(s), coef, dtype=complex)
        ok = np.ones(len(s), bool)
        for m in reversed(an):  # rightmost operator acts first
            occ = (s >> m) & 1
            ok &= occ == 1
            amp *= 1 - 2 * (pc(s, m) & 1)
            s = s & ~(1 << m)
        for m in reversed(cr):
            occ = (s >> m) & 1
            ok &= occ == 0
            amp *= 1 - 2 * (pc(s, m) & 1)
            s = s | (1 << m)
        if not ok.any():
            continue
        j = np.nonzero(ok)[0]
        i = np.searchsorted(st, s[j])
        rows.append(i); cols.append(j); vals.append(amp[j])
    H = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(len(st), len(st)))
    return H, st


def entropies(vec, st, L):
    nm = 2 * L
    full = np.zeros(1 << nm, complex)
    full[st] = vec
    S = []
    for l in range(1, L):
        A = full.reshape(1 << (nm - 2 * l), 1 << (2 * l))  # low bits = first 2l modes
        s = np.linalg.svd(A, compute_uv=False)
        p = s ** 2; p = p[p > 1e-14]
        S.append(float(-(p * np.log(p)).sum()))
    return S


def ground(L, N, tt, phi=None, k=4):
    if phi is None:
        phi = 0.0 if N % 2 == 1 else np.pi
    H, st = build(L, N, tt, phi)
    herm = abs(H - H.getH()).max() if H.nnz else 0
    if H.shape[0] <= 4000:
        w, v = np.linalg.eigh(H.toarray())
    else:
        # rough Lanczos estimate, then shift-invert below it (tiny relative gaps ~1e-6)
        w0 = eigsh(H, k=1, which='SA', tol=1e-6, return_eigenvectors=False)[0]
        w, v = eigsh(H, k=k, sigma=w0 - 1e-3, which='LM', tol=1e-13)
        o = np.argsort(w); w, v = w[o], v[:, o]
    return w, v, st, herm


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument('--L', type=int, nargs='+', default=[4, 6, 8])
    ap.add_argument('--t', type=float, nargs='+', default=[0.0])
    ap.add_argument('--dN', type=int, default=2)
    ap.add_argument('--out', default='ed.json')
    a = ap.parse_args()
    res = []
    for L in a.L:
        for tt in a.t:
            t0 = time.time()
            N0 = int(round(0.9965 * L))
            best = None
            Es = {}
            for N in range(max(0, N0 - a.dN), min(2 * L, N0 + a.dN) + 1):
                w, v, st, herm = ground(L, N, tt)
                Es[N] = [float(x) for x in w[:3]]
                if best is None or w[0] < best[0][0]:
                    best = (w, v, st, N)
            w, v, st, N = best
            S = entropies(v[:, 0], st, L)
            r = dict(L=L, t=tt, N_gs=N, E0=float(w[0]), gap_fixedN=float(w[1] - w[0]),
                     E_by_N=Es, S_l=S, runtime_s=time.time() - t0, hermiticity=float(herm))
            res.append(r)
            print(L, tt, N, w[:3], 'S', np.round(S, 4), '%.1fs' % r['runtime_s'], flush=True)
    json.dump(dict(status="[numerical] ED, fixed-N sectors around free filling, mu=0", runs=res),
              open(M.HERE / a.out, 'w'), indent=1)
