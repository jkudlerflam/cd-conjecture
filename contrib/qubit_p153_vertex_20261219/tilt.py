"""Numerical separation proposals over unequal branch speeds."""
from functools import lru_cache
import numpy as np

from band import adjoint, solve
from endpoints import block
from folded import pair
from reciprocal import sq
from reference import archived


@lru_cache(maxsize=400)
def kernels(L, t, average):
    r = np.log((1+t)/(1-t))
    return tuple((1-t*t)**(i/2)*z.reshape(-1, 4)[:, [0, 3, 1, 2]]
                 for i, z in enumerate(pair(L, r, average)))


def prepare(L, rows, average=False, metric="raw"):
    from folded import normalize, transform
    w = normalize(rows, "all", metric)
    y = transform(rows, w)
    scales = [m[0, 0]/w[0][0, 0] for m in w]
    return L, y, scales, average


def atom(task, v, t, upper=False):
    L, y, scales, avg = task
    c, h, _ = kernels(L, t, avg)
    if v is None:
        return np.vstack([c*0., h])
    return np.vstack([c, v*scales[1]/(1+abs(t)*(1 if upper else -1))*h])


def project(task, a, b, T, samples=1):
    y = task[1][:36]
    D = []
    for t in np.linspace(-T, T, 2*samples+1):
        for v, top in ((a, False), (b, True)):
            D.append(atom(task, v, t, top))
    f = solve(y, D)
    z = y.copy()
    for m, x in zip(D, f):
        z -= (m@block(x@x.T).reshape(4, 16)).reshape(-1, 4, 4)
    return np.sqrt(sq(z)/3), z


def worst(task, a, b, T, z, count=21):
    test = []
    for t in np.linspace(-T, T, count):
        for v, top in ((a, False), (b, True)):
            D = atom(task, v, t, top)
            q = adjoint(D, z)
            e = np.linalg.eigvalsh(q)[-1]
            test.append((e/np.linalg.norm(D), t, top))
    return max(test)


if __name__ == "__main__":
    task = prepare(*archived("even256"))
    for r in (1.5, 2., 2.5, 3.):
        T = (r-1)/(r+1)
        for x in (.06, .08, .10, .12, .14):
            err, z = project(task, x, r*x, T)
            value, t, top = worst(task, x, r*x, T, z)
            print(r, x, f"{err:.6f}", f"{value:.3g}", f"{t:.4g}", top, flush=True)
