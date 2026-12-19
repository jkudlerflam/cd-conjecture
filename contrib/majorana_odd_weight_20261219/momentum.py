"""Joint energy/momentum of every parity block, including seam endpoints."""
from itertools import product
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'd7_scaling_20261218'))
from check import physical, symbol  # noqa: E402


def predicted(length, odd, mass, skew):
    transfer = np.array([[1., skew/2], [-skew/2, 1.]])
    # Momentum in units of pi / length. Keep signs relative to onsite vacuum.
    coefficients = []
    base_q, base_parity = 0, 0
    for r in range(1-odd, length+1, 2):
        k = r*np.pi/length
        energies = symbol(k, transfer, mass)
        if r in (0, length):
            bit = int(mass+skew*np.cos(k) > 0)
            base_q += bit*r
            base_parity += bit
            energies = energies[energies > 0]
            assert len(energies) == 2
        else:
            base_q -= 2*r
            base_parity -= 2
        coefficients.extend((r, e) for e in energies)
    assert len(coefficients) == 2*length
    out = [[] for _ in range(length)]
    for occ in product((0, 1), repeat=2*length):
        if (base_parity+sum(occ)) % 2 != odd:
            continue
        q = base_q+sum(a*b[0] for a, b in zip(occ, coefficients))
        assert q % 2 == 0
        out[(q//2) % length].append(sum((a-.5)*b[1] for a, b in zip(occ, coefficients)))
    return list(map(np.sort, out))


def spin_matrix(h, length, odd, q):
    # T moves the last physical cell to the first. Build the spin T=e^{-iQ} basis.
    dim = 4**length
    indices = set(i for i in range(dim) if i.bit_count() % 2 == odd)
    orbits = []
    while indices:
        j = min(indices)
        orbit = []
        while j in indices:
            orbit.append(j)
            indices.remove(j)
            j = j//4+(dim//4)*(j % 4)
        if (len(orbit)*q) % length == 0:
            orbits.append(orbit)
    columns = np.zeros((dim, len(orbits)), complex)
    for i, orbit in enumerate(orbits):
        phase = (2j*np.pi*q/length)*np.arange(len(orbit))
        columns[orbit, i] = np.exp(phase)/np.sqrt(len(orbit))
    return np.linalg.eigvalsh(columns.T.conj() @ h @ columns)


def test():
    mass = .47
    for skew in (.31, 1.1, -1.1):
        transfer = np.array([[1., skew/2], [-skew/2, 1.]])
        err = 0.
        count = 0
        for length in (3, 4, 5):
            h = physical(length, transfer, mass)
            for odd in (0, 1):
                expect = predicted(length, odd, mass, skew)
                for q, values in enumerate(expect):
                    observed = spin_matrix(h, length, odd, q)
                    assert len(observed) == len(values)
                    err = max(err, np.max(np.abs(values-observed)))
                    count += len(observed)
        print(f'skew {skew:5.2f} levels {count} max error {err:.3g}')
        assert err < 1.e-10


if __name__ == '__main__':
    test()
