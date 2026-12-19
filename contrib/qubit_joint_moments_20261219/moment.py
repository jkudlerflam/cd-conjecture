"""Small SDP for the odd, truncated matrix moment problem.

The primal variables are six full symmetric matrices and one scalar.
All cone matrices are assembled in unwhitened moment coordinates.
"""
import numpy as np
from scipy.sparse import csc_matrix
import clarabel


def hankels(S):
    return [np.block([[S[i+j+b] for j in range(3)] for i in range(3)])
            for b in (0, 1)]


def bounds(r, measurements, S, delta):
    out = hankels(S)
    for k, i, T in measurements:
        n = len(T)
        X = S[k][i:i+n, i:i+n]
        out.extend([X-(1-delta)*T, (1+delta)*T-X])
    return out


def pack(B):
    i, j = np.tril_indices(len(B))
    return B[i, j]*np.where(i == j, 1., np.sqrt(2.))


def unpack(x, n):
    i, j = np.tril_indices(n)
    A = np.zeros((n, n))
    A[i, j] = x*np.where(i == j, 1., 1/np.sqrt(2.))
    A[j, i] = A[i, j]
    return A


def solve(r, measurements, interior=None):
    """Minimize the radius, or maximize a common slack at a fixed radius."""
    dim = 6*r*(r+1)//2
    T0 = np.zeros((6, r, r))
    templates = bounds(r, measurements, T0, 0.)
    size = [len(B) for B in templates]
    cones = [clarabel.PSDTriangleConeT(n) for n in size]
    p, q = np.tril_indices(r)
    def decode(x):
        S = T0.copy()
        S[:, p, q] = x[:-1].reshape((6, -1))
        S[:, q, p] = S[:, p, q]
        return S

    def mats(x):
        S = decode(x)
        out = bounds(r, measurements, S, x[-1] if interior is None else interior)
        if interior is not None:
            out = [B-x[-1]*np.eye(len(B)) for B in out]
        return np.concatenate([pack(B) for B in out])
    eye = np.eye(dim+1)
    b = mats(np.zeros(dim+1))
    A = np.stack([b-mats(e) for e in eye], axis=1)
    c = eye[-1] if interior is None else -eye[-1]
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_iter = 300
    settings.max_threads = 1
    settings.chordal_decomposition_enable = False
    settings.tol_gap_abs = settings.tol_gap_rel = settings.tol_feas = 1.e-10
    solver = clarabel.DefaultSolver(csc_matrix((dim+1, dim+1)), c, csc_matrix(A), b,
                                    cones, settings)
    result = solver.solve()
    x, z = np.array(result.x), np.array(result.z)
    dual = []
    for n in size:
        m = n*(n+1)//2
        dual.append(unpack(z[:m], n))
        z = z[m:]
    return x[-1], decode(x), dual, str(result.status)
