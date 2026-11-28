"""Periodic full-Fock K2 chains from a high-precision physical pair coefficient.

For M>=3 only the same edge can remove the two charged heads made by a
single port, so K2 is the sum of oriented open-pair coefficients.  This
does NOT hold on the two-cell ring and does NOT supply fourth-order K4.
Ordinary physical product states implement the correct Jordan-Wigner
parity twist automatically.  Every full-Fock matrix element is retained.
"""
from __future__ import annotations

import argparse
import itertools
import json
import os
from pathlib import Path
import time

os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
import mpmath as mp
import numpy as np
import scipy.linalg as la

from port2_mp import dense, fock_decompose, matrix_record


def read_matrix(record):
    return mp.matrix([[mp.mpf(a)+1j*mp.mpf(b) for a, b in zip(ar, br)]
                      for ar, br in zip(record['real'], record['imaginary'])])


def embed(pair, cells, local):
    """Ordinary tensor product embedding of oriented pair (j,j+1 mod M)."""
    if cells < 3:
        raise ValueError('The two-cell ring has separate cross-port terms.')
    words = list(itertools.product(range(local), repeat=cells))
    index = {word: i for i, word in enumerate(words)}
    H = np.zeros((len(words), len(words)), complex)
    for col, word in enumerate(words):
        for left in range(cells):
            right = (left+1) % cells
            source = word[left]*local+word[right]
            for target in range(local*local):
                value = pair[target, source]
                if value == 0:
                    continue
                dest = list(word)
                dest[left], dest[right] = divmod(target, local)
                H[index[tuple(dest)], col] += value
    return H, words


def charge_bands(T, M, cells, number):
    # In the physical tensor convention an even fermion number has APBC.
    twist = 0 if number % 2 else np.pi
    one = np.concatenate([la.eigvalsh(T*np.exp(1j*k)+T.conj().T*np.exp(-1j*k)+M)
                          for k in ((2*np.pi*j+twist)/cells for j in range(cells))])
    return np.sort([sum(one[j] for j in subset)
                    for subset in itertools.combinations(range(len(one)), number)])


def chain(record, cells, lambdas):
    mp.mp.dps = max(80, record['dps'])
    n = record['parameters']['n']; local = 2**n
    scalar = mp.mpf(record['scalar'])
    pair_mp = read_matrix(record['matrix_K2'])
    bits = list(itertools.product((0, 1), repeat=2*n))
    decomposition = fock_decompose(pair_mp, bits)
    pair = dense(pair_mp-scalar*mp.eye(local*local))
    free_pair = dense(decomposition['quadratic_lift'])
    H, words = embed(pair, cells, local)
    free, _ = embed(free_pair, cells, local)
    gamma = [mp.mpf(x) for x in record['metadata']['gamma']]
    chi = mp.mpf(record['parameters']['chi'])
    local_bits = list(itertools.product((0, 1), repeat=n))
    charges = np.array([sum(sum(local_bits[x]) for x in word) for word in words])
    field = np.array([float(chi*sum(sum(gamma[j]*local_bits[x][j] for j in range(n)) for x in word))
                      for word in words])
    H += np.diag(field); free += np.diag(field)
    T = dense(read_matrix(record['bulk_hopping']))
    M = dense(read_matrix(record['bulk_onsite_including_field']))
    rows = []; matrix_block_error = 0.; hermiticity = la.norm(H-H.conj().T, 2)
    for number in range(n*cells+1):
        inds = np.flatnonzero(charges == number)
        outside = np.flatnonzero(charges != number)
        matrix_block_error = max(matrix_block_error, float(la.norm(H[np.ix_(outside, inds)])))
        block = H[np.ix_(inds, inds)]
        e, U = la.eigh(block)
        efree = la.eigvalsh(free[np.ix_(inds, inds)])
        expected = charge_bands(T, M, cells, number)
        rows.append(dict(number=number, dimension=len(inds),
            ground_energy_above_scalar_per_lambda_squared=float(e[0]),
            first_eigenvalues_above_scalar_per_lambda_squared=e[:min(8, len(e))].tolist(),
            first_gaps_per_lambda_squared=(e[:min(8, len(e))]-e[0]).tolist(),
            eigenpair_residual=float(la.norm(block@U-U*e)),
            complete_spectrum_difference_from_gaussian=float(max(abs(e-efree))),
            free_discrete_mode_check=float(max(abs(efree-expected))),
            fermion_boundary_condition='periodic' if number % 2 else 'antiperiodic'))
    grounds = np.array([r['ground_energy_above_scalar_per_lambda_squared'] for r in rows])
    ground_number = int(np.argmin(grounds))
    relative_grounds = grounds-min(grounds)
    for row, relative in zip(rows, relative_grounds):
        row['charge_excitation_above_global_ground_per_lambda_squared'] = float(relative)
    max_mode_error = max(r['free_discrete_mode_check'] for r in rows)
    scale = max(la.norm(free, 2), 1e-300)
    assert max_mode_error < 1e-10*scale, (max_mode_error, scale)
    assert matrix_block_error < 1e-12*max(la.norm(H, 2), 1e-300)
    return dict(cells=cells, physical_sites=cells*(n+1), logical_dimension=len(words),
        scalar_per_lambda_squared=mp.nstr(cells*scalar, mp.mp.dps),
        centered_full_Fock_norm=float(la.norm(H, 2)),
        nonquadratic_ring_norm=float(la.norm(H-free, 2)),
        hermiticity_residual=float(hermiticity), charge_leakage=matrix_block_error,
        ground_number=ground_number, charge_sectors=rows,
        physical_charge_gaps=[dict(lam=lam, values=(lam*lam*relative_grounds).tolist()) for lam in lambdas],
        matrix_K2_centered=matrix_record(mp.matrix(H.tolist())) if cells == 3 else None)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--cells', type=int, nargs='+', default=[3, 4, 5])
    parser.add_argument('--lambdas', type=float, nargs='+', default=[.1, .05])
    args = parser.parse_args()
    t0 = time.monotonic(); source = json.loads(args.input.read_text())
    output = dict(scope='full-Fock port-second-order model; not microscopic spectra; no K4 or CFT claim',
        source=str(args.input), source_point=source['point'], parameters=source['parameters'],
        fixed_coefficients_across_sizes=True, rows=[])
    for cells in args.cells:
        output['rows'].append(chain(source, cells, args.lambdas))
        output['runtime_seconds'] = time.monotonic()-t0
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(output, indent=2)+'\n')
        print(json.dumps({k: output['rows'][-1][k] for k in ('cells', 'ground_number', 'nonquadratic_ring_norm', 'hermiticity_residual')}), flush=True)


if __name__ == '__main__':
    main()
