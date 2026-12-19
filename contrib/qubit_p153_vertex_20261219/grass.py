"""A sum-of-squares certificate on the real two-planes in R^4."""
from functools import lru_cache
from itertools import combinations_with_replacement
import numpy as np
from scipy.sparse import csc_matrix, eye, vstack
from flint import arb, arb_mat
import clarabel

from support import dot


def matrices():
    # Left and right multiplication by the three quaternion units.
    A = np.eye(4, dtype=int)
    def multiply(x, y):
        return np.r_[x[0]*y[0]-x[1:]@y[1:],
                     x[0]*y[1:]+y[0]*x[1:]+np.cross(x[1:], y[1:])]
    values = {(): A}
    for i, x in enumerate(A[1:]):
        for j, y in enumerate(A[1:]):
            z = np.stack([multiply(multiply(x, e), y) for e in A], axis=1)
            np.testing.assert_array_equal(z, z.T)
            assert z.trace() == 0
            values[i, j+3] = z
    return {key: arb_mat(v.tolist())*(arb(1)/2) for key, v in values.items()}


def monomials(deg):
    return [t for t in combinations_with_replacement(range(6), deg)
            if t.count(2) < 2 and t.count(5) < 2]


@lru_cache(maxsize=None)
def reduce_term(t):
    for k in (2, 5):
        if t.count(k) >= 2:
            p = list(t)
            p.remove(k)
            p.remove(k)
            z = reduce_term(tuple(p)).copy()
            for j in (k-2, k-1):
                for q, val in reduce_term(tuple(sorted(p+[j, j]))).items():
                    z[q] = z.get(q, 0)-val
            return z
    return {t: 1}


def coefficient_matrix(basis, keys):
    n = len(basis)
    m = np.zeros((len(keys), n*n), dtype=int)
    for i, x in enumerate(basis):
        for j, y in enumerate(basis):
            for z, val in reduce_term(tuple(sorted(x+y))).items():
                m[keys[z], i*n+j] = val
    return m


def sdp(c, maps):
    n = len(c)-1
    terms = []
    cones = [clarabel.ZeroConeT(n)]
    for size, M in maps:
        i, j = np.tril_indices(size)
        terms.append(M[:, i*size+j]*np.where(i == j, 1., np.sqrt(2.)))
        cones.append(clarabel.PSDTriangleConeT(size))
    A = np.hstack(terms)
    d = A.shape[1]
    S = clarabel.DefaultSettings()
    S.verbose = False
    S.max_iter = 300
    S.max_threads = 1
    S.chordal_decomposition_enable = False
    S.tol_gap_abs = S.tol_gap_rel = S.tol_feas = 1.e-10
    result = clarabel.DefaultSolver(csc_matrix((d, d)), A[0],
                                    vstack([csc_matrix(A[1:]), -eye(d)], format="csc"),
                                    np.r_[-c[1:], np.zeros(d)], cones, S).solve()
    x = np.array(result.x)
    out = []
    for size, _ in maps:
        i, j = np.tril_indices(size)
        B = np.zeros((size, size))
        B[i, j] = x[:len(i)]*np.where(i == j, 1., 1/np.sqrt(2.))
        B[j, i] = B[i, j]
        x = x[len(i):]
        e, V = np.linalg.eigh(B)
        out.append(V*np.sqrt(np.maximum(0., e)))
    return out


def sos_lower(phi, degree=2):
    keys = {t: j for j, t in enumerate(
        x for k in range(0, 2*degree+1, 2) for x in monomials(k))}
    P = matrices()
    M = coefficient_matrix(list(P), keys)
    image = [phi(p) for p in P.values()]
    gram = np.array([dot(p, q) for p in P.values() for q in image], dtype=object)
    cost = M@gram
    maps = []
    for parity in (0, 1):
        basis = [x for k in range(parity, degree+1, 2) for x in monomials(k)]
        maps.append((len(basis), coefficient_matrix(basis, keys)))
    factors = sdp(cost.astype(float), maps)
    for F, (_, m) in zip(factors, maps):
        B = arb_mat(F.tolist())
        cost += m@np.array((B*B.transpose()).entries(), dtype=object)
    # cost = captured weight + two sums of squares, and |monomial| <= 1.
    upper = cost[0]+sum(abs(v) for v in cost[1:])
    return (1-upper).sqrt() if upper < 1 else arb(0)
