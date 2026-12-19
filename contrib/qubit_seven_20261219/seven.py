"""A seven-qubit, translation-invariant perturbative compiler for a 25 by 25 bond."""
from itertools import product

DATA = ('000', '001', '100', '101', '110')
WORDS = tuple(x + '01' for x in DATA)
LEFT = tuple(x+'01'+p for x in DATA for p in ('00', '10', '11'))
RIGHT = tuple(s+'01'+y for s in ('00', '01', '10') for y in DATA)
MID = ('001111', '011110', '011111', '101111',
       '111100', '111110', '111111', '111101')
# (left input, new first bit, middle index), each with coefficient one.
FIXED = ((0, 0, 1), (0, 1, 3), (0, 1, 5), (1, 0, 0), (1, 1, 0),
         (1, 1, 6), (2, 0, 1), (2, 1, 6), (3, 0, 0), (3, 0, 3),
         (3, 0, 4), (3, 1, 2), (4, 0, 4), (4, 1, 3), (5, 1, 7),
         (6, 0, 3), (8, 0, 1), (10, 0, 0), (11, 0, 4))
OUT = tuple(s+f for f in '01' for s in MID if f == '0' or s != MID[-1])
PAIRS = tuple(x+'01'+y for x, y in product(DATA, repeat=2))


def factors(r):
    return {(x+y+z)[j:j+r] for x, y, z in product(WORDS, repeat=3)
            for j in range(5)}


def rows():
    """Indices of variables occurring in L + R + A^* B, in row-major order."""
    for u, v in product(PAIRS, repeat=2):
        row = []
        if u[-1] == v[-1]:
            row.append(15*LEFT.index(u[:-1]) + LEFT.index(v[:-1]))
        if u[0] == v[0]:
            row.append(225 + 15*RIGHT.index(u[1:]) + RIGHT.index(v[1:]))
        for d, a, t in FIXED:
            if LEFT[d] == u[:-1] and str(a) == v[0]:
                row.append(450 + 15*OUT.index(MID[t] + u[-1]) + RIGHT.index(v[1:]))
        yield row


def index(w):
    return int(w, 2)


COSTS = (9, 7, 10, 11, 11, 8, 11, 10)
RAISED = {'0100100': 2, '0111011': 2, '1100001': 4, '1100101': 2, '1111001': 4}


def compile_bond(h, weighted=False):
    """Return coefficients of U, sqrt(U), 1. Use weighted=True for the local bound."""
    import numpy as np
    h = np.asarray(h, complex)
    if h.shape != (25, 25) or not np.allclose(h, h.conj().T):
        raise ValueError("Expected a Hermitian five-state bond in pair ordering.")
    D = np.zeros((625, 675))
    for i, terms in enumerate(rows()):
        D[i, terms] = 1
    D = D.reshape(25, 25, -1)
    coeff = np.zeros(675, complex)
    for sign, target, unit in [(1, h.real, 1), (-1, h.imag, 1j)]:
        i, j = np.tril_indices(25, k=0 if sign == 1 else -1)
        M = D[i, j] + sign*D[j, i]
        c, _, rank, _ = np.linalg.lstsq(M, target[i, j], rcond=None)
        assert rank == len(i)
        coeff += unit*c
    L, R, B = coeff.reshape(3, 15, 15)
    A = np.zeros((128, 128), complex)
    for d, a, t in FIXED:
        A[index(str(a)+MID[t]), index(LEFT[d])] = 1
    T = np.zeros_like(A)
    T[np.ix_(list(map(index, OUT)), list(map(index, RIGHT)))] = B
    V = A - T
    F = A.conj().T @ A + T.conj().T @ T
    for W, M in ((LEFT, L), (RIGHT, R)):
        ids = list(map(index, W))
        F[np.ix_(ids, ids)] += M + M.conj().T
    good = factors(7)
    Q = np.diag([float(format(k, '07b').startswith('01111')) for k in range(128)])
    P = np.diag([float(format(k, '07b') not in good) for k in range(128)])
    if weighted:
        weights = np.array([RAISED.get(format(i, '07b'), P[i, i]) for i in range(128)])
        for s, cost in zip(MID, COSTS):
            for a in '01':
                A[index(a+s)] *= np.sqrt(cost)
                T[index(s+a)] *= np.sqrt(cost)
        V = A-T
        return np.diag(weights), V + V.conj().T, F
    return Q, P + V + V.conj().T, F
