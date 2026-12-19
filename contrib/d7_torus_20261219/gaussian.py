"""Gaussian test including pair terms and a scalar, for both twists."""
from functools import lru_cache
import numpy as np
from scipy.linalg import expm


def test(J):
    n = 2
    N = n*J
    size = 2**N
    cells = range(J)
    # Increasing mode order means bit 0 is the least significant.
    ix = np.arange(size)
    def majorana(i, y):
        sign = np.array([(-1)**(k & ((1 << i)-1)).bit_count() for k in range(size)])
        if y:
            sign = sign*(1j*(1-2*((ix >> i) & 1)))
        return ix ^ (1 << i), sign
    a = [majorana(i, False) for i in range(N)]
    b = [majorana(i, True) for i in range(N)]
    T = np.array([[.57, -.2], [-.12, .73]])
    for seam in (-1, 1):
        H = np.zeros((size, size), complex)
        def add(u, v, w):
            i, g = u
            j, h = v
            H[i[j], ix] += 1j*w*g[j]*h
        for r in cells:
            for block in (a, b):
                add(block[2*r], block[2*r+1], .12)
            for i, j in np.ndindex(2, 2):
                add(a[2*r+i], a[2*((r+1) % J)+j], T[i, j]*(seam if r == J-1 else 1))
        np.testing.assert_allclose(H, H.conj().T)
        K = expm(-.07*H)
        scalar = K[0, 0].real
        K /= scalar
        # Coordinates of the exterior exponent in the order bars up, inputs down.
        def pair(mask):
            return mask % size, int(format(mask >> N, '0%db' % N)[::-1], 2)
        Z = {(i, j): K[pair(2**i+2**j)] for j in range(2*N) for i in range(j)}

        @lru_cache(None)
        def pfaff(mask):
            if not mask:
                return 1.
            a = mask & -mask
            i = a.bit_length()-1
            rem = mask ^ a
            total = 0.
            tmp = rem
            sign = 1
            while tmp:
                b = tmp & -tmp
                total += sign*Z[i, b.bit_length()-1]*pfaff(rem ^ b)
                sign = -sign
                tmp ^= b
            return total

        err = max(abs(K[pair(m)]-pfaff(m)) for m in range(1 << (2*N)))
        assert err < 1e-12 and abs(scalar-1) > 1e-5 and abs(K[5, 0]) > .01
        print(f'J {J}, seam {seam:+d}, scalar {scalar:.8f}, Gaussian error {err:.3g}')


if __name__ == '__main__':
    test(3)
    test(4)
