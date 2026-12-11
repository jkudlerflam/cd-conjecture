"""One-cell exact diagonalization P[n+2]P per charge sector: is the code state (walls P,
endpoint zeros, no heads) the lowest state in each even sector, and what is the margin
against the cheapest head-pair (neutral) rearrangement?  Margin = min over Q of
[E_min(Q+1) + E_min(Q'-1)] - E_code(Q) - E_code(Q') over code charges (two cells exchange
one unit of charge via a head pair)."""
import sys, json, warnings
import numpy as np
warnings.filterwarnings("ignore")
from micro_model import reference_apply, layout, WALL, BULK
import bond as B

def sectors(p):
    kinds = layout(p["n"], 1); letters = [WALL if k == "W" else BULK for k in kinds]
    shape = [len(l) for l in letters]; dim = int(np.prod(shape))
    H = np.zeros((dim, dim))
    for i in range(dim):
        v = np.zeros(dim); v[i] = 1; H[:, i] = reference_apply(p, v.reshape(shape), kinds).ravel()
    q = np.zeros(shape)
    for i, l in enumerate(letters):
        s = [1]*len(shape); s[i] = len(l); q = q + np.array([B.CHARGE[x] for x in l]).reshape(s)
    q = q.ravel()
    out = {}
    for Q in sorted(set(q)):
        idx = np.nonzero(q == Q)[0]
        out[int(Q)] = float(np.linalg.eigvalsh(H[np.ix_(idx, idx)])[0])
    return out

def margin(p):
    E = sectors(p); n = p["n"]
    code = {2*k: E[2*k] for k in range(n+1)}
    m = min(E[Q+1] + E[Qp-1] - E[Q] - E[Qp] for Q in code for Qp in code if Q+1 in E and Qp-1 in E)
    return m, E

if __name__ == "__main__":
    base = json.loads(sys.argv[1])
    for g in (0.01, 0.02, 0.05, 0.1):
        for lam in (0.003, 0.01, 0.03):
            p = dict(base, g=g, lam=lam)
            m, E = margin(p)
            print("g=%.3f lam=%.3f head-pair margin=%+.4f" % (g, lam, m))
