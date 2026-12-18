"""Finite checks on a two-orbital example with rational Fermi angles."""
from itertools import product
from math import exp, pi, sqrt
import numpy as np


def energies(J, nu):
    k = 2*pi*(np.arange(J)+nu)/J
    return (-2*np.cos(k)[:, None]+np.array([-1, 1])).ravel()


def casimir(J, a):
    # h(k) = [[-2 cos k, exp(ik)], [exp(-ik), -2 cos k]].
    e_inf = -2*sqrt(3)/pi-1/3
    z = 0.0
    for nu in [0.0, 0.5]:
        e = energies(J, nu)
        seas = J*(np.minimum(e, 0).sum()-J*e_inf)
        if nu:
            assert (e < 0).sum() % 2 == 0
            shift = seas
        sign = (-1 if not nu else 1)*(-1)**int((e < 0).sum())
        q = np.exp(-a*J*np.abs(e))
        z += 0.5*exp(-a*seas)*(np.prod(1+q)+sign*np.prod(1-q))
    return shift, z


def limit(a):
    u = sqrt(3)
    q = np.exp(-2*pi*a*u*(np.arange(100)+0.5))
    r = np.exp(-2*pi*a*u*np.arange(1, 101))
    z = (0.5*exp(a*pi*u/3)*(np.prod(1+q)**8+np.prod(1-q)**8)
         + 8*exp(-2*a*pi*u/3)*np.prod(1+r)**8)
    return -pi*u/3, z


def spin_check(J):
    # Intercell hopping matrix [[-1,1],[0,-1]]. Insert the JW strings
    # on each two-cell spin bond in local order, even on the closing bond.
    max_error = max_scaled = 0.
    for parity in [0, 1]:
        nu = 0.5*(1-parity)
        e = energies(J, nu)
        states = [s for s in range(4**J) if s.bit_count() % 2 == parity]
        lookup = {s: i for i, s in enumerate(states)}
        H = np.zeros((len(states), len(states)))
        V = np.zeros(len(states))
        for col, s in enumerate(states):
            for x in range(J):
                ids = [i % (2*J) for i in range(2*x, 2*x+4)]
                bits = [(s >> i) & 1 for i in ids]
                V[col] += bits[0]*bits[1]
                for l, r, hop in [(0, 2, -1), (0, 3, 1), (1, 3, -1)]:
                    if bits[l] != bits[r]:
                        row = lookup[s ^ (1 << ids[l]) ^ (1 << ids[r])]
                        H[row, col] += hop*(-1)**sum(bits[l+1:r])
        assert np.array_equal(H, H.T)
        free = [sum(e[i] for i in range(2*J) if (s >> i) & 1) for s in states]
        max_error = max(max_error, np.max(np.abs(np.linalg.eigvalsh(H)-np.sort(free))))
        # Test (4) for onsite repulsion and attraction, epsilon=1/J.
        # The two equal diagonal densities are 1/2 and the off-diagonal
        # vanishes because the integral of exp(ik) over the singly occupied
        # arcs pi/3 < |k| < 2pi/3 is zero.
        vinf = 1/4
        shift = np.minimum(e, 0).sum()
        for sign, alpha in product([-1, 1], [0.25, 0.5]):
            eig = np.linalg.eigvalsh(np.diag(sign*(V-J*vinf)/J)-alpha*H)[-1]+alpha*shift
            max_scaled = max(max_scaled, eig*J/(1+1/alpha))
    assert max_error < 1e-11 and max_scaled < 1
    print(f'J={J}  max spin error {max_error:.3g}  finite form ratio {max_scaled:.6g}')


def covariance(J, nu, ell):
    k = 2*pi*(np.arange(J)+nu)/J
    idx = np.arange(ell)
    d = idx[:, None]-idx[None, :]
    def entries(r):
        out = np.zeros(r.shape+(2, 2), complex)
        exact = out.copy()
        for sign in [-1, 1]:
            angle = pi*(1 if sign == 1 else 2)/3
            mask = -2*np.cos(k)+sign < -1e-12
            for i, j in product([0, 1], repeat=2):
                mult = 0.5*(sign if i != j else 1)
                m = r+j-i
                out[:, :, i, j] += mult*np.exp(1j*m[:, :, None]*k[mask]).sum(axis=2)/J
                exact[:, :, i, j] += mult*np.sinc(m*angle/pi)*angle/pi
        def mat(t):
            return t.transpose(0, 2, 1, 3).reshape(2*ell, 2*ell)
        return mat(out), mat(exact)
    C, D = entries(d)
    return np.abs(np.linalg.eigvalsh(C-D)).sum()*J/ell


if __name__ == '__main__':
    for J in [3, 4, 5]:
        spin_check(J)
    a = 0.43
    x, y = limit(a)
    print('offset and partition limit', f'{x:.10f}', f'{y:.10f}')
    for J in [12, 48, 192, 768, 3072]:
        shift, z = casimir(J, a)
        print(f'J={J:4d}  offset error {shift-x:.5g}  trace error {z-y:.5g}')
    assert abs(shift-x) < 1e-5 and abs(z-y) < 2e-5
    ratios = [covariance(J, nu, ell)
              for J, nu, ell in product([48, 61, 240, 499], [0, 0.5], [1, 6, 12])]
    print('max scaled covariance trace norm', f'{max(ratios):.6g}')
    assert max(ratios) < 5
