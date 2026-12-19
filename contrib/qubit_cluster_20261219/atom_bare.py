"""Fourth order vacuum-to-atom difference in the full physical qubit basis."""
import numpy as np

from dressing import matrices


def bare(L, u, z):
    mu = 2-2*u+z
    d, T, W = matrices(L, u, mu)
    r = (d > 0)/np.maximum(1, d)
    v = np.zeros(len(d), complex)
    v[2**np.arange(L)] = (-1j)**np.arange(L)/np.sqrt(L)
    tr = r*(T@v)
    t2 = T@tr
    values = np.array([np.vdot(tr, tr), np.vdot(t2, r*t2), np.vdot(tr, W@tr)])
    expected = np.array([L-4, (L-6)*(L-7)+4*(L-6)/3+1, (-3*(mu+6)/2-u)*(L-4)])
    assert np.allclose(values, expected, rtol=0, atol=1e-10)
    c = 2*(-values[1]+values[2]+(L+z/2)*values[0])-L*(-2*mu-14/3)
    assert abs(c-(26-16*u+8*z)) < 1e-10
    # Check the energy of the compressed one-particle column as well.
    state = 2*(W@v-T@tr+L*v)
    assert np.linalg.norm((state+z*v)[d == 0]) < 1e-10
    print(f"L={L} u={u:g} z={z:g} bare={c.real:.9f}")


if __name__ == "__main__":
    for u, z in [(4.5, 0.), (4.45, .01)]:
        for L in (8, 12, 16):
            bare(L, u, z)
