"""Endpoint cone projection and real-ball certificates for reciprocal speed bands."""
import clarabel
import numpy as np
from flint import arb, arb_mat
from scipy.sparse import csc_matrix, eye

from endpoints import block, design
from reciprocal import as_ball, data, mid, projection, sq, split
from reference import archived, BRANCHES


def triangle():
    i, j = np.tril_indices(8)
    basis = np.zeros((len(i), 8, 8))
    basis[np.arange(len(i)), i, j] = np.where(i == j, 1., 1/np.sqrt(2))
    basis[np.arange(len(i)), j, i] = np.where(i == j, 1., 1/np.sqrt(2))
    return basis


BASE = triangle()


def design_at(rays, v, half):
    if not half:
        return design(rays, v)
    C, H, _ = rays
    D = np.vstack([np.zeros_like(C), H]) if v is None else np.vstack([C, v*H])
    return np.hstack([D, np.zeros_like(D)])


def root(X):
    e, V = np.linalg.eigh(X)
    return V*np.sqrt(np.maximum(0, e))


def solve(y, designs):
    """Proposal only. Recover PSD witnesses by factoring approximate matrices."""
    scales = []
    mats = []
    for D in designs:
        scales.append(1/np.sqrt(np.repeat(np.linalg.norm(D[:, :2], axis=0), 4)))
        s = scales[-1]
        cols = np.stack([block(x).reshape(4, 16) for x in BASE*s[:, None]*s])
        mats.append((D@cols).reshape(36, -1).T)
    A = np.hstack(mats)
    dimension = A.shape[1]
    psd = [clarabel.PSDTriangleConeT(8) for _ in designs]
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_iter = 300
    settings.max_threads = 1
    settings.chordal_decomposition_enable = False
    settings.tol_gap_abs = settings.tol_gap_rel = settings.tol_feas = 5.e-12
    solver = clarabel.DefaultSolver(csc_matrix(A.T@A), -(A.T@y.ravel()),
                                    -eye(dimension, format="csc"), np.zeros(dimension),
                                    psd, settings)
    result = solver.solve()
    x = np.array(result.x).reshape(-1, 36)
    factors = [s[:, None]*root((z@BASE.reshape(36, 64)).reshape(8, 8))
               for z, s in zip(x, scales)]
    return factors


def adjoint(D, R):
    U, W, p, q = (D.T@R.reshape(len(R), 16)).reshape(4, 4, 4)
    Z = (p+q.T)/2
    return np.block([[split(U)[0], Z], [Z.T, split(W)[0]]])


def pd(M):
    # Symmetric input, Sylvester criterion.
    return all(arb_mat(M[:i, :i].tolist()).det() > 0 for i in range(1, len(M)+1))


def certify(y, designs, factors, extra, channels=3):
    R = y.copy()
    for D, X in zip(designs, factors, strict=True):
        Z = as_ball(X)
        R -= (D@block(Z@Z.T).reshape(4, 16)).reshape(-1, 4, 4)
    upper = ((sq(R)+extra)/channels).sqrt()

    # Subtract a small interior normal on the C,H rows only. All diagonal
    # design columns are nonnegative with strictly positive column sums.
    probs = [adjoint(D, R) for D in designs]
    n = len(designs[0])
    # The flux columns have disjoint support from the positive columns.
    normal = as_ball(np.zeros((n, 4, 4)))
    active = np.any(mid(designs[0][:, :2]) > 0, axis=1)
    for D in designs[1:]:
        active |= np.any(mid(D[:, :2]) > 0, axis=1)
    normal[active] = as_ball(np.eye(4))
    margins = [adjoint(D, normal) for D in designs]
    peak = 0.
    for Q, S in zip(probs, margins):
        s = 1/np.sqrt(np.diagonal(mid(S)))
        peak = max(peak, np.linalg.eigvalsh(mid(Q)*s*s[:, None])[-1])
    shift = arb(float(peak+1.e-13))
    for _ in range(12):
        if all(pd(shift*S-Q) for Q, S in zip(probs, margins)):
            break
        shift *= 2
    else:
        raise ArithmeticError("strict separator not verified")
    dual = R-shift*normal
    dot = (dual*y).sum()
    assert dot > 0
    lower = ((dot*dot/sq(dual)+extra)/channels).sqrt()
    return lower, upper


def problem(L, rows, region="all", metric="raw", average=True, flux=True):
    obs, rays = data(L, rows, region, metric, average)
    def run(a, b, verify=True):
        half = b is None or not flux
        channels = 3 if flux else 2
        y = np.concatenate(obs[:2] if half else obs)
        if a == b:
            speeds = [a]
        else:
            speeds = [a, b]
        designs = [design_at(rays, v, half) for v in speeds]
        extra = (1-projection(obs, rays)) if half and flux else arb(0)
        factors = solve(mid(y), list(map(mid, designs)))
        if verify:
            return certify(y, designs, factors, extra, channels)
        residual = mid(y)
        for D, X in zip(designs, factors):
            residual -= (mid(D)@block(X@X.T).reshape(4, 16)).reshape(-1, 4, 4)
        return np.sqrt((sq(residual)+float(extra))/channels)
    return run
