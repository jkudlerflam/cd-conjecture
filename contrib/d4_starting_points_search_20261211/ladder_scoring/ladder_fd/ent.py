"""Ring entanglement of the k=0 ground state of one residue-content sector (lad.py basis expanded to real space).
usage: python3 ent.py POINT L CONT [sparse|l1,l2,..]   (sparse: only l = 3,6,..,L/2)
Block = rungs [0, l), l = 1..L/2.  Reduced density matrix is block diagonal in the block's (leg-resolved) particle
content; each block handled densely.  Writes data/ent_POINT_L_CONT.json."""
import sys
from common import *
from scipy.sparse.linalg import eigsh
from scipy import sparse
from numba import njit

@njit(cache=True)
def rot(s, k, L):
    k = k % L
    if k == 0:
        return s
    mask = (np.int64(1) << L) - 1
    return ((s << k) | (s >> (L - k))) & mask

@njit(cache=True)
def expand(RA, RB, per, v, L, m):
    n = 0
    for i in range(RA.shape[0]):
        n += per[i]
    A = np.empty(n, np.int64); B = np.empty(n, np.int64); P = np.empty(n, np.float64)
    j = 0
    for i in range(RA.shape[0]):
        amp = v[i] / np.sqrt(per[i])
        for q in range(per[i]):
            A[j] = rot(RA[i], q * m, L); B[j] = rot(RB[i], q * m, L); P[j] = amp; j += 1
    return A, B, P

def entropies(A, B, P, L, m, ls):
    out = {}
    for l in ls:
        mask = (1 << l) - 1
        ka = (A & mask) * (1 << l) + (B & mask)        # block key (< 2^(2l))
        # block content code: residues of block particles, separated by leg (both conserved overall only jointly)
        ur, ir = np.unique(ka, return_inverse=True)
        uc, ic = np.unique(np.stack([A >> l, B >> l], axis=1), axis=0, return_inverse=True)  # rest key, no overflow
        ic = ic.ravel()
        Psi = sparse.csr_matrix((P, (ir, ic)), shape=(len(ur), len(uc)))
        # sector label of each block row: residue content (legs merged) of the block
        lab = np.zeros(len(ur), np.int64)
        for j in range(l):
            bit_a = (ur >> (l + j)) & 1; bit_b = (ur >> j) & 1
            lab += (bit_a + bit_b) * (l + 1) ** (j % m) * 1
        # (above: count per residue class, base l+1)
        S = 0.0; S2 = 0.0; spec = []
        for g in np.unique(lab):
            rows = np.nonzero(lab == g)[0]
            Pg = Psi[rows]
            if Pg.shape[0] <= Pg.shape[1]:
                R = (Pg @ Pg.T).toarray()
            else:
                R = (Pg.T @ Pg).toarray()
            w = np.linalg.eigvalsh(R)
            w = w[w > 1e-14]
            S -= np.sum(w * np.log(w)); S2 += np.sum(w * w)
            spec.extend(w.tolist())
        out[l] = dict(S=float(S), S2=float(-np.log(S2)), rank=len(spec))
        print(l, '%.6f %.6f' % (S, -np.log(S2)), len(ur), len(uc), flush=True)
    return out

if __name__ == '__main__':
    name, L, cont = sys.argv[1], int(sys.argv[2]), tuple(int(c) for c in sys.argv[3])
    kidx = 0
    M, t = model(name, L)
    RA, RB, per = M.basis(cont, kidx)
    H = M.H(cont, kidx)
    if H.shape[0] <= 1500:
        e, V = np.linalg.eigh(H.toarray()); e0, v = e[0], V[:, 0]
    else:
        e, V = eigsh(H, k=2, which='SA', tol=1e-12); i = np.argmin(e); e0, v = e[i], V[:, i]
    v = np.real(v)
    A, B, P = expand(RA, RB, per, v, L, M.m)
    print('E0/t', e0 / t, 'dim real space', len(A), 'norm', np.sum(P * P), flush=True)
    ls = range(1, L // 2 + 1) if len(sys.argv) < 5 else (sorted(set(range(3, L // 2 + 1, 3)) | {L // 2}) if sys.argv[4] == 'sparse'
          else [int(x) for x in sys.argv[4].split(',')])
    res = entropies(A, B, P, L, M.m, ls)
    json.dump(dict(point=name, L=L, cont=sys.argv[3], E0=e0 / t, S=res),
              open(os.path.join(OUT, 'ent_%s_L%d_%s.json' % (name, L, sys.argv[3])), 'w'))
