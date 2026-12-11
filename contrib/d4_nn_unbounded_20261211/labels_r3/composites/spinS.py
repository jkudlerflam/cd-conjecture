"""Spin-S SU(2) two-site operators: S_A.S_B (X), channel projectors Pi_J, permutation P, and polynomials in X.
Basis |m_a>|m_b>, index a*n+b with a = S - m (a=0 is m=+S).  Charges q = n-1-a = m+S (integers) for U(1) Sz."""
import numpy as np


def spin_ops(S):
    n = int(round(2 * S + 1))
    m = S - np.arange(n)
    Sz = np.diag(m)
    Sp = np.zeros((n, n))
    for a in range(1, n):          # S+ |m> = sqrt(S(S+1)-m(m+1)) |m+1>, |m> at index a, |m+1> at a-1
        Sp[a - 1, a] = np.sqrt(S * (S + 1) - m[a] * (m[a] + 1))
    Sx = (Sp + Sp.T) / 2
    Sy = (Sp - Sp.T) / 2j
    return n, Sx, Sy, Sz


def XAB(S):
    n, Sx, Sy, Sz = spin_ops(S)
    return np.real(np.kron(Sx, Sx) + np.kron(Sy, Sy) + np.kron(Sz, Sz)), n


def xJ(S, J):
    return 0.5 * (J * (J + 1) - 2 * S * (S + 1))


def proj(S):
    """dict J -> Pi_J on V_S (x) V_S, by Lagrange interpolation in X."""
    X, n = XAB(S)
    Js = np.arange(0, int(round(2 * S)) + 1)
    I = np.eye(n * n)
    out = {}
    for J in Js:
        M = I.copy()
        for K in Js:
            if K != J:
                M = M @ (X - xJ(S, K) * I) / (xJ(S, J) - xJ(S, K))
        out[int(J)] = M
    return out


def perm(n):
    P = np.zeros((n * n, n * n))
    for a in range(n):
        for b in range(n):
            P[b * n + a, a * n + b] = 1
    return P


def antisym_channels(S):
    """J with (-1)^(2S-J) = -1, i.e. exchange-antisymmetric channels of V_S (x) V_S."""
    tS = int(round(2 * S))
    return [J for J in range(tS + 1) if (tS - J) % 2 == 1]


def charges(S):
    n = int(round(2 * S + 1))
    return np.arange(n)[::-1].copy()   # q = m + S


if __name__ == '__main__':
    for S in (0.5, 1, 1.5, 2):
        Pi = proj(S); n = int(2 * S + 1)
        P = perm(n)
        Pr = sum((-1) ** (int(2 * S) - J) * Pi[J] for J in Pi)
        print(S, 'P = sum (-1)^(2S-J) Pi_J :', np.allclose(P, Pr), ' sum Pi = 1:', np.allclose(sum(Pi.values()), np.eye(n * n)),
              ' antisym', antisym_channels(S))
