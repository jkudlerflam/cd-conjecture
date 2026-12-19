"""Kernels for separately reflected current pairs, possibly nonreciprocal."""
from functools import lru_cache
import numpy as np
from detuned import weight
from speeds import window

SIGNS = np.array([1., -1.])


@lru_cache(maxsize=4)
def geometry(L, average_bonds=True):
    _, w, left = weight(L)
    right = left[:, ::-1]
    y = np.arange(L)+.5
    middle = np.zeros((3, L))
    centres = L//2+np.arange(-1, 2)*(L//32)
    for i, j in enumerate(centres):
        for c in [j-1, j]:
            indices, f = window(c, w)
            middle[i, indices] += f/2
    np.testing.assert_allclose(middle@y, centres)
    h = np.zeros_like(middle)
    if average_bonds:
        h[:, :-1] = (middle[:, 1:]+middle[:, :-1])/2
    else:
        for i, j in enumerate(centres):
            indices, f = window(j-1, w)
            h[i, indices] = f
    np.testing.assert_allclose(h@(y+.5), centres)
    def select(xs, rows):
        ix = np.any(rows, axis=0)
        return xs[ix]/L, rows[:, ix]
    return (select(y, left), select(y, right),
            select(y+.5, h), select(y, middle))


def kernel(x, y, frac):
    answer = np.empty((2, 2, len(x), len(y)))
    for i, j in np.ndindex(2, 2):
        arg = SIGNS[i]*frac[i]*x[:, None] - SIGNS[j]*frac[j]*y[None, :]
        answer[i, j] = np.pi**2 * frac[i]*frac[j]/np.sin(np.pi*arg)**2
    return answer


def pair(L, log_ratio, average_bonds=True):
    """Multipliers for -L^2 C and 2pi L^4 times the two connected vertices.
    log_ratio is log(v_R / v_L), with geometric mean speed set to one.
    """
    left, right, h, j = geometry(L, average_bonds)
    v = np.exp(SIGNS*log_ratio/2)
    frac = v[::-1]/v.sum()
    x, wl = left
    z, wr = right
    raw = kernel(x, z, frac)
    C = (wl @ raw @ wr.T).transpose(2, 3, 0, 1).reshape(9, 2, 2)
    out = [C]
    for (y, wy), factor in ((h, v), (j, SIGNS*v*v)):
        dl = wl @ kernel(x, y, frac)
        dr = wr @ kernel(z, y, frac)
        data = np.einsum("auly,bury,cy,u->clrab", dl, dr, wy, factor, optimize=True)
        out.append(data.reshape(27, 2, 2))
    return tuple(out)


def model(L, amplitudes, logs, average_bonds=True):
    """Each pair has a 4x2 matrix of overlaps and log(v_geometric), log(v_R/v_L)."""
    rows = [np.zeros((n, 4, 4)) for n in (9, 27, 27)]
    for F, (logspeed, ratio) in zip(amplitudes, logs, strict=True):
        for degree, gram in enumerate(pair(L, ratio, average_bonds)):
            rows[degree] += np.exp(degree*logspeed)*(F @ gram @ F.T)
    return tuple(rows)


def pack(L, centres, arrays):
    # Measurement retains every disjoint insertion. At 256 sites this
    # includes four extra rows at each end outside all three filters.
    sites, weights = geometry(L)[-1]
    centres = np.asarray(centres)
    assert np.all(np.diff(centres) == 1)
    ix = np.searchsorted(centres+.5, L*sites)
    np.testing.assert_array_equal(centres[ix]+.5, L*sites)
    f = np.zeros((3, len(centres)))
    f[:, ix] = weights
    np.testing.assert_allclose(f@(centres+.5), L//2+np.arange(-1, 2)*(L//32))
    C = arrays["corr"].reshape(3, 4, 3, 4).transpose(0, 2, 1, 3)
    def vertex(i):
        raw = np.tensordot(f, arrays["vertex"][:, i], axes=1)
        return raw.reshape(3, 3, 4, 3, 4).transpose(0, 1, 3, 2, 4).reshape(27, 4, 4)
    return -L**2*C.reshape(9, 4, 4), 2*np.pi*L**4*vertex(0), 2*np.pi*L**4*vertex(1)


def subsets(name):
    assert name in ("all", "inner", "central", "sides")
    axes = np.indices((3, 3, 3)).reshape(3, -1)
    b, x, y = axes
    pairs = (x >= (name == "inner")) & (y >= (name == "inner"))
    mids = pairs.copy()
    if name == "central":
        mids &= b == 1
    if name == "sides":
        mids &= b != 1
    return pairs[:9], mids, mids


def normalize(rows, base="all", metric="raw"):
    assert metric in ("raw", "unit")
    chosen = subsets(base)
    C = rows[0][chosen[0]]
    scale = np.ones(4)
    if metric == "unit":
        scale = np.mean(np.diagonal(C, axis1=1, axis2=2)**2, axis=0)**(-.25)
    change = np.outer(scale, scale)
    return tuple(change/np.linalg.norm(Z[idx]*change) for Z, idx in zip(rows, chosen))


def transform(rows, weights, subset="all"):
    return np.concatenate([z[t]*w for z, w, t in zip(rows, weights, subsets(subset))])
