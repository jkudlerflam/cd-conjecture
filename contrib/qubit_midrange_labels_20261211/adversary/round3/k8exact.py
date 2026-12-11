"""Round-3 adversary: non-perturbative check of the K8 eps^6 elements (independent of advhier/khier's
order-by-order Schur + des Cloizeaux code).  Builds the microscopic H(eps) = sum_k eps^k H_k (NN chain
micro.default_jets(1); K8 legs at order 5 = c_combo SWAP=K8 spec) on N <= NCAP, takes P4 = configurations with all
cyclic gaps >= 4 (KNOWN FLAW: H_eff then has an eps^4-scale eigenvalue, see REVIEW3 s.1), forms the exact Loewdin
partitioning H_eff(E=0) = H_PP - H_PQ H_QQ^-1 H_QP at several eps, and fits (H_eff(K8) - H_eff(base))/eps^6 as a
polynomial in eps.  At E=0 this equals the des Cloizeaux H_eff through eps^7 (P2\\P4 admixture is O(eps)).
Only micro.py (chain definition) and advhier.pattern_op (bit-pattern operator) are imported.
usage: python k8exact.py L [NCAP]"""
import sys, os, numpy as np, json
from scipy import sparse
from scipy.sparse.linalg import eigsh, splu
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../../qubit_mobile_labels_20261210/exchange_order'))
sys.path.insert(0, os.path.join(HERE, '..'))
import micro
from advhier import pattern_op

L = int(sys.argv[1]); NCAP = int(sys.argv[2]) if len(sys.argv) > 2 else 6
def win(lo, hi, ins, outs, amp):
    offs = tuple(range(lo, hi + 1))
    return (offs, tuple(int(o in ins) for o in offs), tuple(int(o in outs) for o in offs), amp)
K8 = [win(-1, 6, [0, 6], [-1, 2, 5], 1.0), win(-2, 5, [-2, 4], [-1, 2, 5], 1.0)]
pc = np.array([bin(i).count('1') for i in range(1 << L)]); basis = np.flatnonzero(pc <= NCAP)
Hb = micro.microscopic(L, micro.default_jets(1), 6, 0.)
Hb = [sparse.csr_matrix(h.real)[basis][:, basis].tocsr() for h in Hb]
P5 = sparse.csr_matrix(pattern_op(L, K8).real)[basis][:, basis].tocsr()
occ = lambda s: [j for j in range(L) if (s >> j) & 1]
def gapsok(s):
    o = occ(s)
    return len(o) < 2 or all(((o[(i + 1) % len(o)] - o[i]) % L) >= 4 for i in range(len(o)))
w = np.array([i for i, s in enumerate(basis) if gapsok(int(s))])
qi = np.setdiff1d(np.arange(len(basis)), w); d = len(w); words = basis[w]
print('L', L, 'dim', len(basis), 'd(P4)=', d, flush=True)

def heff(eps, swap, check=False):
    H = sum(eps ** k * h for k, h in enumerate(Hb))
    if swap: H = H + eps ** 5 * P5
    H = H.tocsr(); A = H[w][:, w].toarray(); B = H[qi][:, w].toarray(); Cq = H[qi][:, qi].tocsc()
    X = splu(Cq, permc_spec='MMD_AT_PLUS_A').solve(B)
    He = A - B.T @ X; He = (He + He.T) / 2
    if check:
        print('  eps', eps, 'max|eig H_eff|/eps^6', np.abs(np.linalg.eigvalsh(He)).max() / eps ** 6, flush=True)
    return He

epss = np.array([0.05, 0.065, 0.08, 0.095, 0.11])
D = np.array([(heff(e, True, e in (0.05, 0.11)) - heff(e, False)) / e ** 6 for e in epss])
X = np.vander(epss, 4, increasing=True)
C = np.linalg.lstsq(X, D.reshape(len(epss), -1), rcond=None)[0].reshape(4, d, d)
c6, c7 = C[0], C[1]
fitres = float(np.abs((X @ C.reshape(4, -1) - D.reshape(len(epss), -1))).max())
def canon(a, b):
    best = None
    for s in range(L):
        k = (tuple(sorted((x - s) % L for x in a)), tuple(sorted((x - s) % L for x in b)))
        best = k if best is None or k < best else best
    return best
shapes = {}
for i in range(d):
    for j in range(d):
        if i != j and abs(c6[i, j]) > 1e-3:
            a, b = occ(int(words[i])), occ(int(words[j]))
            shapes.setdefault(canon(a, b), set()).add(round(float(c6[i, j]), 4))
for k, v in sorted(shapes.items(), key=lambda kv: (len(kv[0][0]), kv[0])):
    print('eps^6 offdiag (K8 - base)', k, sorted(v))
print('fit residual (in eps^6 units)', fitres)
json.dump(dict(L=L, NCAP=NCAP, d=d, fitres=fitres, shapes={str(k): sorted(v) for k, v in shapes.items()}),
          open(os.path.join(HERE, f'k8exact_L{L}.json'), 'w'), indent=1)
