"""Composites checks, own code.
(1) C2 contact degree: exact 1st- and 2nd-order (resolvent) channel energies for two ferro clusters of k spin-s0
    sites coupled on one bond by a random SU(2)-invariant h_c; polynomial-degree test in X_J.
(2) r3_comp_spin1_channels docstring: bond(stat='fermi', w=2t) = -t * graded permutation + one-site + const."""
import numpy as np, sys, itertools
sys.path.insert(0, '../../candidates')

def spin(s):
    n = int(round(2*s+1)); m = s - np.arange(n)
    Sp = np.zeros((n, n))
    for i in range(1, n): Sp[i-1, i] = np.sqrt(s*(s+1) - m[i]*(m[i]+1))
    return (Sp+Sp.T)/2, (Sp-Sp.T)/2j, np.diag(m)

def site_op(o, i, N, n):
    return np.kron(np.kron(np.eye(n**i), o), np.eye(n**(N-i-1)))

def check_c2(s0, k, seed=3):
    Sx, Sy, Sz = spin(s0); n = Sx.shape[0]; N = 2*k
    ops = [[site_op(o, i, N, n) for o in (Sx, Sy, Sz)] for i in range(N)]
    dot = lambda i, j: np.real(sum(ops[i][a] @ ops[j][a] for a in range(3)))
    # intra-cluster ferro: -S_i.S_j (Heisenberg ferro, ground = max spin)
    H0 = -sum(dot(i, i+1) for i in range(N-1) if i != k-1)
    X1 = dot(k-1, k)
    rng = np.random.default_rng(seed)
    deg = int(round(2*s0))
    coef = rng.normal(size=deg)
    hc = sum(coef[p] * np.linalg.matrix_power(X1, p+1) for p in range(deg))   # general SU(2)-inv two-site op
    w, V = np.linalg.eigh(H0)
    E0 = w[0]; P = V[:, np.abs(w-E0) < 1e-9]
    Q = V[:, np.abs(w-E0) >= 1e-9]; R = Q @ np.diag(1/(E0 - w[np.abs(w-E0) >= 1e-9])) @ Q.T
    S = k*s0
    Stot = [sum(ops[i][a] for i in range(N)) for a in range(3)]
    S2 = np.real(sum(A@A for A in Stot))
    # diagonalise S^2 inside P
    M = P.T @ S2 @ P; ws, U = np.linalg.eigh(M); Pb = P @ U
    J = np.round((-1+np.sqrt(1+4*ws))/2, 6)
    e1 = np.real(np.diag(Pb.T @ hc @ Pb)); e2 = np.real(np.diag(Pb.T @ hc @ R @ hc @ Pb))
    Js = sorted(set(J)); X = np.array([(j*(j+1) - 2*S*(S+1))/2 for j in Js])
    E1 = np.array([e1[J == j].mean() for j in Js]); E2 = np.array([e2[J == j].mean() for j in Js])
    def res(y, D):
        if D+1 >= len(y): return 0.0
        p = np.polyfit(X, y, D); return np.abs(np.polyval(p, X)-y).max()/np.abs(y).max()
    print('s0=%g k=%d S=%g: first order res deg %d,%d: %.1e %.1e | second order res deg %d,%d: %.1e %.1e' %
          (s0, k, S, deg-1, deg, res(E1, deg-1), res(E1, deg), 2*deg-1, 2*deg, res(E2, 2*deg-1), res(E2, 2*deg)))

check_c2(1, 3); check_c2(0.5, 4); check_c2(1.5, 2)

# (2) SU(3|1) identity
from r3_comp_spin1_channels import bond
h = bond(t=1.0, e=(0.0, -2.0, 0.0), stat='fermi')
Pg = np.zeros((16, 16)); par = [0, 1, 1, 1]
for a in range(4):
    for b in range(4): Pg[4*b+a, 4*a+b] = (-1)**(par[a]*par[b])
n = np.diag([0., 1, 1, 1]); I = np.eye(4)
D = h - (-1.0*Pg)
# fit D = c0 + c1 (n x 1 + 1 x n)
A = np.stack([np.eye(16).ravel(), (np.kron(n, I)+np.kron(I, n)).ravel()], 1)
cf, *_ = np.linalg.lstsq(A, D.ravel(), rcond=None)
print('bond + t*Pg = %.3f + %.3f (n1+n2), residual %.1e; hermitian %s' % (cf[0], cf[1], np.abs(A@cf - D.ravel()).max(), np.allclose(h, h.T)))
