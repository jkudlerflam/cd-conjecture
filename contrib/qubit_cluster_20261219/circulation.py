"""Small chamber checks of the tilted odd-hopping bound and its staircase identity."""
from itertools import combinations_with_replacement
import numpy as np
from scipy.linalg import eigvalsh
from angle_resonance import profile


def check(count, length, c):
    basis = list(combinations_with_replacement(range(length), count))
    index = {x: j for j, x in enumerate(basis)}
    n = len(index)
    r, mass, d = profile(c)
    omega = np.r_[0, d[0], d[1]*r**np.arange(length+5)].cumsum()

    def weight(x):
        return np.prod([omega[v-u+1] for u, v in zip(x, x[1:])])

    real = np.zeros((n, n))
    odd = np.zeros((n, n), complex)
    nearest = np.zeros_like(odd)
    path = np.zeros_like(odd)
    w = np.array([weight(x) for x in basis])
    for j, x in enumerate(basis):
        real[j, j] = (6*c+2*mass)*count - sum(
            2. if u == v else 2/3 if v == u+1 else 0. for u, v in zip(x, x[1:]))
        for i in range(count):
            def shift(t):
                return x[:i]+(x[i]+t,)+x[i+1:]

            for step, amp, imag in ((1, -4*c-mass, 2), (2, c, -1)):
                y = shift(step)
                if y in index:
                    h = index[y]
                    real[h, j] = real[j, h] = amp
                    odd[h, j] = 1j*imag
                    odd[j, h] = -1j*imag

            y = shift(1)
            if y in index:
                h = index[y]
                a = x[i]-x[i-1]+1 if i > 0 else None
                b = x[i+1]-x[i] if i < count-1 else None
                def factor(t):
                    left = 1 if a is None else omega[a+t]
                    right = 1 if b is None else omega[b+1-t]
                    return left*right
                val = (2-factor(2)/factor(1)-factor(-1)/factor(0))*w[j]*w[h]
                nearest[h, j], nearest[j, h] = 1j*val, -1j*val

    for s in combinations_with_replacement(range(length), count-2):
        for p in range(length):
            for gap in range(1, length-p):
                coords = ((p, p+gap-1), (p, p+gap), (p+1, p+gap))
                triple = [index[tuple(sorted(s+t))] for t in coords]
                val = weight(s)**2*(2*omega[gap]*omega[gap+1]
                      -omega[gap]*omega[gap+2]-omega[gap-1]*omega[gap+1])
                for j, h in zip(triple, triple[1:]):
                    path[h, j] += 1j*val
                    path[j, h] -= 1j*val
    # In finite support the nearest form includes edges of two-step paths
    # leaving the range, so use exactly the unrestricted infinite coefficients.
    if count == 2:
        np.testing.assert_allclose(nearest, path, atol=1e-13)
    lo = eigvalsh(odd, real, subset_by_index=(n-1, n-1))[0]
    assert lo > 0
    print(count, length, n, f"{lo:.8f}", f"{lo/count:.8f}")


if __name__ == "__main__":
    print("N y-length dimension norm norm/N")
    for N, sites in ((2, 16), (2, 32), (3, 9), (3, 14), (4, 8), (5, 7), (6, 7)):
        check(N, sites, np.cos(.06))
