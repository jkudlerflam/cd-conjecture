"""Check of lemma C2 (contact degree) against exact diagonalisation.
Two ferromagnetic clusters of k spin-s0 sites (intra-cluster bond -K * Pi_{2 s0}, i.e. the max-spin projector, so each
cluster's ground space is the multiplet V_S, S = k s0), coupled across ONE bond by lambda * h_c, h_c = sum_J e_J Pi_J a
generic SU(2)-invariant two-site operator (s0 = 3/2: the most general SU(2)-invariant d = 4 bond).
Exact: the 2S+1 lowest levels in Sz = 0 are E_J(lambda), J = 0..2S (identified by <S_tot^2>).
Lemma: d E_J/d lambda at 0 is a polynomial of degree <= 2 s0 in X_J = [J(J+1) - 2S(S+1)]/2, the lambda^2 coefficient a
polynomial of degree <= 4 s0 (capped at 2S); the SU(2S+1) permutation P needs degree exactly 2S.
usage: OMP_NUM_THREADS=1 python3 effmodel_contact_degree.py s0 k"""
import sys, json, os
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from spinS import spin_ops, proj, xJ

s0 = float(sys.argv[1]); k = int(sys.argv[2]); K = 1.0
n0, Sx, Sy, Sz = spin_ops(s0)
N = 2 * k
m0 = s0 - np.arange(n0)
# Sz = 0 basis
import itertools
confs = [c for c in itertools.product(range(n0), repeat=N) if abs(sum(m0[a] for a in c)) < 1e-9]
idx = {c: i for i, c in enumerate(confs)}
D = len(confs)
Pi = proj(s0)
rng = np.random.default_rng(1)
e = rng.normal(size=len(Pi)); e -= e.mean()
hc = sum(e[J] * Pi[J] for J in Pi)
hK = -K * Pi[int(round(2 * s0))]


def bond_sparse(h, i):
    rows, cols, vals = [], [], []
    for c in confs:
        a, b = c[i], c[i + 1]
        col = h[:, a * n0 + b]
        for ab in np.nonzero(np.abs(col) > 1e-13)[0]:
            c2 = list(c); c2[i], c2[i + 1] = divmod(ab, n0)
            c2 = tuple(c2)
            if c2 in idx:
                rows.append(idx[c2]); cols.append(idx[c]); vals.append(col[ab])
    return sp.csr_matrix((vals, (rows, cols)), shape=(D, D))


H0 = sum(bond_sparse(hK, i) for i in range(N - 1) if i != k - 1)
V = bond_sparse(hc, k - 1)
# total S^2 in this sector
def site_op(o, i):
    return o
Stot2 = None
ops = [Sx, Sy, Sz]
def apply_tot(op, v):
    out = np.zeros_like(v, dtype=complex)
    for i in range(N):
        for c, j in idx.items():
            pass
    return out
S = k * s0
nl = int(round(2 * S + 1))
lams = np.array([0.005, 0.01, 0.02, 0.04]) * K


def levels(lam):
    H = (H0 + lam * V).tocsc()
    w, U = sla.eigsh(H, k=nl + 2, which='SA', tol=1e-13) if D > 2000 else np.linalg.eigh(H.toarray())
    o = np.argsort(w); w = w[o][:nl]; U = U[:, o][:, :nl]
    return w, U

# identify J by continuity from small lambda: use S_total^2 computed from a dense rep of the low vectors
def S2_of(U):
    # S^2 = sum_ij S_i.S_j ; build via two-site X operators
    X2, _ = None, None
    from spinS import XAB
    X, _ = XAB(s0)
    tot = np.full(U.shape[1], N * s0 * (s0 + 1))
    for i in range(N):
        for j in range(i + 1, N):
            # X on (i,j) non-adjacent: build by permuting: act on conf list
            rows, cols, vals = [], [], []
            for c in confs:
                a, b = c[i], c[j]
                col = X[:, a * n0 + b]
                for ab in np.nonzero(np.abs(col) > 1e-13)[0]:
                    c2 = list(c); c2[i], c2[j] = divmod(ab, n0); c2 = tuple(c2)
                    rows.append(idx[c2]); cols.append(idx[c]); vals.append(col[ab])
            M = sp.csr_matrix((vals, (rows, cols)), shape=(D, D))
            tot = tot + 2 * np.real(np.einsum('ij,ij->j', U.conj(), M @ U))
    return tot

E = []
for lam in lams:
    w, U = levels(lam)
    s2 = S2_of(U)
    J = np.rint((-1 + np.sqrt(1 + 4 * s2)) / 2).astype(int)
    order = np.argsort(J)
    assert sorted(J) == list(range(nl)), (J, s2)
    E.append(w[order])
E = np.array(E)                      # E[lam, J]
E0 = -K * (N - 2)                    # unperturbed (ferro clusters: each bond gives -K)
Js = np.arange(nl); XJ = np.array([xJ(S, J) for J in Js])
# Richardson: E - E0 = a lam + b lam^2 + c lam^3 ...
A = np.vstack([lams, lams ** 2, lams ** 3, lams ** 4]).T
coef = np.linalg.lstsq(A, E - E0, rcond=None)[0]
a1, a2 = coef[0], coef[1]
res = {}
for name, y, rmax in (('first', a1, int(round(2 * s0))), ('second', a2, min(int(round(4 * s0)), nl - 1))):
    rr = {}
    for r in range(0, nl):
        p = np.polyfit(XJ, y, r)
        rr[r] = float(np.max(np.abs(np.polyval(p, XJ) - y)) / (np.max(np.abs(y)) + 1e-30))
    res[name] = dict(values=y.tolist(), fit_residual_by_degree=rr, lemma_degree=rmax)
# distance of degree-r polynomials from P (values (-1)^(2S-J))
Pv = np.array([(-1) ** (int(round(2 * S)) - J) for J in Js], float)
res['P_best_fit_residual_by_degree'] = {r: float(np.max(np.abs(np.polyval(np.polyfit(XJ, Pv, r), XJ) - Pv))) for r in range(nl)}
res.update(s0=s0, k=k, S=S, D=D, e=e.tolist())
print(json.dumps(res, indent=1))
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), f'data_contact_s{s0}_k{k}.json'), 'w'))
