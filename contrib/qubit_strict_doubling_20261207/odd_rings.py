"""Periodic-ring test for the four-term qubit candidate at h=1.755.

Run as a module from the repository root. All momenta and both physical spin
parities are included, also at odd L. Energies use the coefficient of ZZ as one.
"""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

# The common solver sets the numerical libraries to one thread per worker.
from contrib.d2_central_charge_20261110.spectrum import build, orbits

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh


PARAMETERS = dict(Jx=0.5, Jy=-0.5, Dz=1/16, Jz=1.0, hz=-1.755)
TOL = 1e-9


def eigenpairs(matrix, seed):
    size = matrix.shape[0]
    if size <= 100:
        values, vectors = eigh(matrix.toarray(), subset_by_index=(0, min(1, size-1)))
    else:
        rng = np.random.default_rng(seed)
        start = rng.normal(size=size) + 1j*rng.normal(size=size)
        values, vectors = eigsh(matrix, k=2, which="SA", tol=2e-11,
                                ncv=28, maxiter=5000, v0=start)
        order = np.argsort(values)
        values, vectors = values[order], vectors[:, order]
    residual = np.max(np.linalg.norm(matrix @ vectors - vectors*values, axis=0))
    assert residual < 2e-8, residual
    return values, vectors, float(residual)


def staggered_chirality(length, momentum, data):
    """Normalized physical sum (-1)^j (X_j Y_{j+2} - Y_j X_{j+2})/L.

    Translating a word in the target orbit supplies its target Bloch phase.
    The observable is invariant under the uniform z rotation used for H.
    """
    reps, ids, shifts, periods = data
    target_k = (momentum + length//2) % length
    sources = (periods.astype(int)*momentum) % length == 0
    targets = (periods.astype(int)*target_k) % length == 0
    words = reps[sources]
    source_period = periods[sources]
    position = np.full(len(reps), -1, dtype=int)
    position[targets] = np.arange(np.count_nonzero(targets))
    rows, columns, entries = [], [], []
    for j in range(length):
        left = length - 1 - j
        right = length - 1 - ((j + 2) % length)
        flipped = words ^ (1 << left) ^ (1 << right)
        orbit = ids[flipped]
        amplitude = 2j * (((words >> left) & 1) - ((words >> right) & 1))
        use = targets[orbit] & (amplitude != 0)
        phase = np.exp(2j*np.pi*target_k/length * shifts[flipped[use]])
        norm = np.sqrt(source_period[use] / periods[orbit[use]])
        rows.append(position[orbit[use]])
        columns.append(np.flatnonzero(use))
        entries.append((-1)**j * amplitude[use] * phase * norm / length)
    return coo_matrix((np.concatenate(entries), (np.concatenate(rows), np.concatenate(columns))),
                      shape=(targets.sum(), sources.sum())).tocsr()


def ring(length):
    bases = [orbits(length, parity) for parity in (0, 1)]
    blocks = {}
    total = 0
    residual = 0.0
    for parity, basis in enumerate(bases):
        for k in range(length):
            matrix, _ = build(length, k, PARAMETERS, basis)
            total += matrix.shape[0]
            energies, vectors, err = eigenpairs(matrix, 1207000 + 100*length + 30*parity + k)
            blocks[parity, k] = (energies, vectors)
            residual = max(residual, err)
    assert total == 2**length
    ground = min(energies[0] for energies, _ in blocks.values())
    mult = sum(int(np.sum(energies < ground + TOL)) for energies, _ in blocks.values())
    ground_blocks = []
    for (parity, k), (energies, vectors) in blocks.items():
        if energies[0] > ground + TOL:
            continue
        assert len(energies) < 2 or energies[1]-ground > TOL
        record = dict(parity=parity, k=k)
        if length % 2 == 0:
            partner = (k + length//2) % length
            target_e, target_v = blocks[parity, partner]
            assert len(target_e) < 2 or target_e[1]-target_e[0] > TOL
            operator = staggered_chirality(length, k, bases[parity])
            image = operator @ vectors[:, 0]
            record.update(pi_gap=float(target_e[0]-ground),
                          pi_matrix_element=float(abs(np.vdot(target_v[:, 0], image))),
                          chirality_squared=float(np.vdot(image, image).real))
        ground_blocks.append(record)
    result = dict(L=length, E0=float(ground), multiplicity=mult, ground_blocks=ground_blocks,
                  dimension=total, max_residual=residual)
    print(json.dumps(result), flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("lengths", nargs="+", type=int)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if min(args.lengths) < 6:
        parser.error("Use L >= 6, which has both spin parities at every momentum.")
    if args.workers == 1:
        rows = [ring(length) for length in args.lengths]
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            rows = list(pool.map(ring, args.lengths))
    args.output.write_text(json.dumps(rows, indent=2) + "\n")


if __name__ == "__main__":
    main()
