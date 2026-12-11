"""CO4: spin-3/2 Pauli/Sp(4) line h = -(r Pi_0 + Pi_2) (literal d = 4 NN bond).  Ring ED in Sz=0, ground state,
gap, entanglement chord fit c (l >= 2), at L = 8, 10.  Checks whether the r = 1.5 reading 4.29 is a c > 3 signal."""
import numpy as np, sys, scipy.sparse.linalg as sla
sys.path.insert(0, '.')
import edtools as E
from comp_checks import spin
Sx, Sy, Sz = spin(1.5)
X = np.real(np.kron(Sx, Sx) + np.kron(Sy, Sy) + np.kron(Sz, Sz))
xs = {J: 0.5*(J*(J+1)) - 15/4 for J in range(4)}
Pi = {}
for J in xs:
    M = np.eye(16)
    for K in xs:
        if K != J: M = M @ (X - xs[K]*np.eye(16)) / (xs[J]-xs[K])
    Pi[J] = M
mz = 2*np.diag(Sz).real  # 3,1,-1,-3
def ent(psi, L, l):
    s = np.linalg.svd(psi.reshape(4**l, 4**(L-l)), compute_uv=False)**2; s = s[s > 1e-14]; return -np.sum(s*np.log(s))
for L in (8, 10):
    basis = E.sector(L, 4, [int(v) for v in mz], 0)
    for r in (1.0, 1.5, 2.0, 4.0):
        h = -(r*Pi[0] + Pi[2])
        H = E.build(h, L, 4, basis)
        w, v = sla.eigsh(H, k=4, which='SA', tol=1e-11); o = np.argsort(w); w = w[o]
        psi = np.zeros(4**L); psi[basis] = v[:, o[0]]
        ls = np.arange(2, L//2+1); S = np.array([ent(psi, L, l) for l in ls])
        x = np.log(L/np.pi*np.sin(np.pi*ls/L)); c = 3*np.polyfit(x, S, 1)[0]
        print('L=%d r=%.1f E0/L=%.5f gaps(Sz=0)=%s c_chord=%.2f S(L/2)=%.4f' % (L, r, w[0]/L, np.round(w[1:]-w[0], 4), c, S[-1]), flush=True)
