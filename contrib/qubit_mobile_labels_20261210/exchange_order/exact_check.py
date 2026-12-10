"""End-to-end validation of the energy-dependent hierarchy + Hermitian (metric) reduction:
exact dense diagonalisation of the full microscopic H(eps) = sum eps^k H_k on L=12 vs the eigenvalues of
eps^6 (h6 + eps h7 + eps^2 h8 + eps^3 h9).  Truncation error should scale as eps^10."""
import sys, json
import numpy as np
from micro import default_jets, microscopic
from effective import heff
q = int(sys.argv[1]); L = int(sys.argv[2])
J = default_jets(q, alpha=float(sys.argv[3]) if len(sys.argv) > 3 else 0.)
w, h, A, B, info = heff(L, J, 9, check_quadratic=False)
H = [x.toarray() for x in microscopic(L, J, 9)]
n = len(w); rows = []
for eps in (0.12, 0.08, 0.05):
    Hf = sum(eps**k*H[k] for k in range(len(H)))
    ev = np.linalg.eigvalsh(Hf)
    idx = np.argsort(np.abs(ev))[:n]; ex = np.sort(ev[idx])
    gap_next = np.sort(np.abs(ev))[n]
    r = {}
    for top in (0, 1, 2, 3):
        He = eps**6*sum(eps**j*h[j] for j in range(top+1))
        r[6+top] = float(np.abs(np.sort(np.linalg.eigvalsh(He)) - ex).max())
    rows.append(dict(eps=eps, max_err_by_truncation_order=r, eps6_band=float(np.abs(ex).max()), next_level=float(gap_next)))
    print(rows[-1], flush=True)
json.dump(dict(q=q, L=L, P4=n, rows=rows), open(f'exact_check_q{q}_L{L}.json', 'w'), indent=1)
