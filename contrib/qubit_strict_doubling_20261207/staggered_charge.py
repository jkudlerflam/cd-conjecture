"""Can a uniform qubit bond select a nonzero conserved staggered bond charge?

Units set the allowed flip amplitude to one. The disjoint-CZ change of basis
in LOCAL_MARKERS.md keeps the charge diagonal and all hopping elements negative.
"""
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh


def charge_blocks(length):
    words = np.arange(2**length)
    z = np.array([1-2*((words >> j) & 1) for j in range(length)])
    bonds = z * np.roll(z, -1, axis=0)
    charges = ((-1)**np.arange(length) @ bonds)
    blocks = []
    for charge in np.unique(charges):
        if charge < 0:  # one-site translation gives the negative-charge spectrum
            continue
        basis = words[charges == charge]
        indices = np.full(len(words), -1, dtype=int)
        indices[basis] = np.arange(len(basis))
        rows, cols = [], []
        for j in range(length):
            allowed = z[(j-1) % length, basis] == z[(j+1) % length, basis]
            rows.extend(indices[basis[allowed] ^ (1 << j)])
            cols.extend(np.flatnonzero(allowed))
        assert all(row >= 0 for row in rows)
        matrix = coo_matrix((-np.ones(len(rows)), (rows, cols)),
                            shape=(len(basis), len(basis))).tocsr()
        assert (matrix-matrix.T).nnz == 0
        blocks.append((charge, matrix, bonds[:, basis].sum(0), z[:, basis].sum(0)))
    assert sum(b[1].shape[0] * (1 if b[0] == 0 else 2) for b in blocks) == 2**length
    return blocks


def main():
    for length in (12, 16):
        blocks = charge_blocks(length)
        smallest = (np.inf, None, None)
        count = 0
        for coupling in np.linspace(-4, 4, 17):
            for field in np.linspace(0, 4, 9):
                energies = []
                for _, hopping, bonds, magnetization in blocks:
                    diagonal = coupling*bonds - field*magnetization
                    if hopping.nnz == 0:
                        energy = diagonal.min()
                    else:
                        matrix = hopping + diags(diagonal)
                        # A positive initial vector has overlap with a lowest
                        # Perron vector even when the graph is disconnected.
                        energy = eigsh(matrix, k=1, which="SA", tol=1e-10,
                                       v0=np.ones(matrix.shape[0]), return_eigenvectors=False)[0]
                    energies.append(energy)
                gap = min(energies[1:]) - energies[0]
                assert gap > 1e-7
                smallest = min(smallest, (gap, coupling, field))
                count += 1
        print(f"L={length}, Q=0 wins at {count} points, minimum charge gap {smallest[0]:.9f} "
              f"at v={smallest[1]:g}, h={smallest[2]:g}")


if __name__ == "__main__":
    main()
