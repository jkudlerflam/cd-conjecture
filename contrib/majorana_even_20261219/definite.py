"""Independently integrate the change of a definite matrix pencil through zero."""
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvalsh


def check(a, seed):
    rng = np.random.default_rng(seed)
    z = rng.standard_normal((len(a), len(a))) + 1j*rng.standard_normal((len(a), len(a)))
    m = (z+z.T.conj())/2
    d = np.diag(a)
    roots = eigvalsh(-m, d)
    edge = max(abs(roots)) + 1
    points = np.unique(np.r_[roots, 0.])

    def integrate(x):
        w = np.linalg.eigvalsh(x*d+m)
        return np.minimum(w, 0).sum() - (x*sum(a)+np.trace(m).real if x < 0 else 0.)

    val, err = quad(integrate, -edge, edge, points=points, epsabs=1e-11, epsrel=1e-11)
    l = np.array([[1/i if i == j else np.log(i/j)/(i-j) for i in a] for j in a])
    theory = -0.5*np.sum(l*abs(m)**2)
    step = 0.25
    slope = (eigvalsh(step*np.eye(len(a))-m, d)-roots).sum()/step
    assert abs(slope-np.sum(1/np.array(a))) < 1e-10
    assert abs(theory-val) < 1e-10 and err < 1e-9
    print(a, "integral", f"{val:.9f}", "formula", f"{theory:.9f}",
          "position slope", f"{slope:.9f}")


if __name__ == "__main__":
    for i, v in enumerate(([1, 4], [0.25, 1, 1], [0.1, 0.3, 1, 3, 6],
                           [2, 2, 2, 2], [1., 1.001, 7., 21.])):
        check(v, 19+i)
