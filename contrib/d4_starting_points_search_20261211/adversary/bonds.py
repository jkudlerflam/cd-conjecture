"""Independent bond constructions (adversary). No imports from teammates' folders."""
import numpy as np

def spin_ops(s):
    m = np.arange(s, -s - 1, -1)
    d = len(m)
    Sz = np.diag(m)
    Sp = np.zeros((d, d))
    for i in range(1, d):
        Sp[i - 1, i] = np.sqrt(s * (s + 1) - m[i] * (m[i] + 1))
    Sx = (Sp + Sp.T) / 2
    Sy = (Sp - Sp.T) / 2j
    return Sx, Sy, Sz, m

def SS(s):
    Sx, Sy, Sz, _ = spin_ops(s)
    X = np.kron(Sx, Sx) + np.kron(Sy, Sy) + np.kron(Sz, Sz)
    return X.real

def projectors32():
    X = SS(1.5)
    w, V = np.linalg.eigh(X)
    P = {}
    for J in range(4):
        x = 0.5 * (J * (J + 1) - 2 * 3.75)
        idx = np.abs(w - x) < 1e-8
        P[J] = V[:, idx] @ V[:, idx].T
        assert idx.sum() == 2 * J + 1
    return P, X

def spin32_bond(lam):
    P, _ = projectors32()
    return sum(lam[J] * P[J] for J in range(4))

def swap(d=4):
    S = np.zeros((d * d, d * d))
    for a in range(d):
        for b in range(d):
            S[b * d + a, a * d + b] = 1
    return S

def spinorb_four():
    """h = 4 (S.S)(T.T), site = S (x) T, spin-1/2 each; basis index = 2*s + t."""
    X = SS(0.5)  # on (s_i, s_j)
    # build on (s_i t_i)(s_j t_j): S.S acts on s_i,s_j ; T.T on t_i,t_j
    d = 4
    H = np.zeros((16, 16))
    for si in range(2):
        for ti in range(2):
            for sj in range(2):
                for tj in range(2):
                    for si2 in range(2):
                        for ti2 in range(2):
                            for sj2 in range(2):
                                for tj2 in range(2):
                                    v = 4 * X[si * 2 + sj, si2 * 2 + sj2] * X[ti * 2 + tj, ti2 * 2 + tj2]
                                    if v != 0:
                                        H[(2 * si + ti) * 4 + 2 * sj + tj, (2 * si2 + ti2) * 4 + 2 * sj2 + tj2] += v
    return H

def su4_xxz(D):
    d = 4
    H = np.zeros((16, 16))
    for a in range(d):
        for b in range(d):
            if a != b:
                H[b * d + a, a * d + b] += 1   # E^{ab} (x) E^{ba}: |a b> -> |b a>
        H[a * d + a, a * d + a] += D
    return H

def sp4_bond(J0, J2):
    P, _ = projectors32()
    return -(J0 * P[0] + J2 * P[2])
