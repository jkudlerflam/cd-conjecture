"""Compare tilted vacuum sources from the microscopic spin matrices and the gap inverse."""
import numpy as np
from scipy.sparse import diags, eye
from scipy.linalg import solve_banded
from dressing import matrices


def gap_inverse(u, mu, angle, size=96):
    A = np.zeros((5, size))
    A[0, 2:] = A[4, :-2] = -2.
    A[1, 1:] = A[3, :-1] = -2*u*np.sin(angle)
    A[2] = -2*mu
    A[2, :2] -= [2, 2/3]
    v = np.zeros(size)
    v[:2] = [2*u*np.sin(angle), 4/3]
    return v@solve_banded((2, 2), A, v)


def ring(L, u, mu, angle):
    penalty, T, W = matrices(L, u*np.exp(1j*angle), mu)
    two = [k for k in np.flatnonzero(penalty == 0) if int(k).bit_count() == 2]
    R = diags((penalty > 0)/np.maximum(1, penalty))
    t = T[:, 0].toarray().ravel()
    v = (2*(T@R@T@R@t-W@R@t))[two]
    for j, item in enumerate(two):
        a, b = [i for i in range(L) if (item >> i) & 1]
        expected = {2: 2*u*np.sin(angle), 3: 4/3}.get(min(b-a, L-b+a), 0)
        assert abs(v[j]-expected) < 1e-12
    H = 2*(W[two][:, two] + L*eye(len(two)) - T[two]@R@T[:, two])
    return np.vdot(v, np.linalg.solve(H.toarray(), v)).real/L


if __name__ == "__main__":
    u, mu = 4.45, -7.1
    for theta in (0., .01, -.075, .15):
        exact = gap_inverse(u, mu, theta)
        assert abs(exact-gap_inverse(u, mu, theta, size=48)) < 1e-13
        values = [ring(L, u, mu, theta) for L in (8, 12, 16)]
        print(f"theta {theta:6.3f} ring 8 12 16 and line", *[f"{s:.10f}" for s in values+[exact]])
        assert abs(values[-1]-exact) < 2e-4
