"""Total spin of open-chain and ring ground states at L=8 along the SU(4)->p4c cut (exact ED)."""
import numpy as np, scipy.sparse.linalg as sla, sys
import bonds as B
from edring import registry
L = 8; d = 4
Sx, Sy, Sz, _ = B.spin_ops(1.5)
def apply1(op, v, j):
    return np.matmul(op, v.reshape(d ** j, d, -1)).reshape(-1)
def S2(v):
    out = 0
    for op in (Sx, Sy, Sz):
        w = sum(apply1(op, v.astype(complex), j) for j in range(L))
        out += np.vdot(w, w).real
    return out
for name in sys.argv[1:]:
    h = registry(name)
    for pbc in (0, 1):
        def mv(v):
            o = np.zeros_like(v)
            for j in range(L - 1): o += np.matmul(h, v.reshape(d ** j, 16, -1)).reshape(-1)
            if pbc:
                T = v.reshape(d, d ** (L - 2), d).transpose(2, 0, 1).reshape(16, -1)
                o += (h @ T).reshape(d, d, -1).transpose(1, 2, 0).reshape(-1)
            return o
        w, V = sla.eigsh(sla.LinearOperator((d ** L,) * 2, matvec=mv), k=6, which='SA')
        o = np.argsort(w)
        info = [(round(w[i] - w[o[0]], 4), round(S2(V[:, i]), 2)) for i in o]
        print(name, 'PBC' if pbc else 'OBC', 'E-E0, <S^2>:', info)
