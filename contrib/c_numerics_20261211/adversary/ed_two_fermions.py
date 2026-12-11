"""Adversary: two cells, n=2, TWO fermions (charge Q=4, half filling). Effective 6x6 code
Hamiltonian by des Cloizeaux projection, compared with the Jordan-Wigner (physical-order)
fermionic matrix of sum c^dag_{1,i} T_ik c_{2,k} + h.c. This is the multi-fermion sign check
the micro_d8 seeded DMRG relies on (it embeds a tenpy fermionic MPS as bosonic amplitudes).
Uses micro_d8/ed_two_cells.sector_hamiltonian (model building, already verified against bond.py)."""
import sys, json, time
from itertools import combinations
import numpy as np
from scipy.sparse.linalg import eigsh
sys.path.insert(0, '../micro_d8'); sys.path.insert(0, '../../d8_wall_band_20261204')
from ed_two_cells import sector_hamiltonian, code_index
from band import transfer

p = json.loads(sys.argv[1]); n = p['n']; assert n == 2
t0 = time.time()
H, sec, letters, shape = sector_hamiltonian(p, 2, 4)
orbs = [(c, i) for c in range(2) for i in range(n)]       # physical order
configs = list(combinations(range(2*n), 2))               # 6 two-fermion states
codes = []
for cf in configs:
    st = []
    for c in range(2):
        st += ["P", "0"] + ["1" if orbs.index((c, j)) in cf else "0" for j in range(n)] + ["0"]
    st.append("P")
    codes.append(code_index(sec, letters, shape, st))
ev, V = eigsh(H, k=10, which="SA", tol=1e-14, ncv=60)
o = np.argsort(ev); ev, V = ev[o], V[:, o]
wts = (V[codes, :]**2).sum(0)
sel = np.sort(np.argsort(-wts)[:6])
O = V[np.ix_(codes, sel)]; S = O @ O.T
w_, U_ = np.linalg.eigh(S); Sh = U_ @ np.diag(w_**-0.5) @ U_.T
Heff = Sh @ O @ np.diag(ev[sel]) @ O.T @ Sh
sc = p['lam']**2*p['g']**2
T = transfer(n, p['D'], p['a'], p['w'], p.get('termination', 0.0))
# fermionic JW matrix of h = sum_{ik} T_ik c^dag_{(0,i)} c_{(1,k)} + h.c. on 2-fermion states
def apply_cdc(a, b, cf):   # c^dag_a c_b |cf>, cf sorted tuple, returns (sign, newcf) or None
    if b not in cf: return None
    s = (-1)**sum(1 for x in cf if x < b); rest = tuple(x for x in cf if x != b)
    if a in rest: return None
    s *= (-1)**sum(1 for x in rest if x < a)
    return s, tuple(sorted(rest + (a,)))
F = np.zeros((6, 6))
for j, cf in enumerate(configs):
    for i in range(n):
        for k in range(n):
            for (a, b, amp) in [(orbs.index((0, i)), orbs.index((1, k)), T[i, k]), (orbs.index((1, k)), orbs.index((0, i)), T[i, k])]:
                r = apply_cdc(a, b, cf)
                if r: F[configs.index(r[1]), j] += r[0]*amp
X = Heff/sc
off = X - np.diag(np.diag(X))
mask = np.abs(F) > 0
ratio = off[mask]/F[mask]
res = dict(p=p, dim=len(sec), seconds=time.time()-t0, evals=ev.tolist(), sel=sel.tolist(), code_weight=wts[sel].tolist(),
           configs=configs, Heff_over_l2g2=X.tolist(), F_jw=F.tolist(), ratio_offdiag_to_JW=ratio.tolist(),
           sign_agree=bool(np.all(ratio > 0)), max_offdiag_outside_JW=float(np.abs(off[~mask]).max()))
print(json.dumps(res, indent=1))
