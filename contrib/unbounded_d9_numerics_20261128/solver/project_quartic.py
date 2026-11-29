"""Project the empty-vacuum quartic coefficient on specified leading roots.

This is not the complete Fermi-sea forward matrix: higher Fock degrees,
port-fourth-order terms, readout distortion, and auxiliary residuals remain.
The output keeps that qualification on every dimensionless budget.
"""
import argparse
import itertools
import json
from pathlib import Path

import numpy as np
import scipy.linalg as la


def array(record):
    return np.array(record['real'], dtype=float)+1j*np.array(record['imaginary'], dtype=float)


def record(matrix):
    return {'real': matrix.real.tolist(), 'imaginary': matrix.imag.tolist()}


def calculate(data, leading):
    n = data['parameters']['n']
    roots = leading['roots']
    if len(roots) != 2*n:
        raise ValueError('Projection requires the specified complete leading-root set.')
    g_ratio = float(data['parameters']['g'])/leading['parameters']['g']
    speeds = g_ratio*g_ratio*np.array([abs(r['slope_per_lambda_squared']) for r in roots])
    vectors = [array(r['eigenvector']) for r in roots]
    local_waves = [np.r_[u, np.exp(1j*r['k'])*u] for r, u in zip(roots, vectors)]
    local_pairs = [tuple(x) for x in data['pair_indices']]
    root_pairs = list(itertools.combinations(range(len(roots)), 2))
    W = np.array([[local_waves[a][i]*local_waves[b][j]-local_waves[a][j]*local_waves[b][i]
                   for a, b in root_pairs] for i, j in local_pairs])
    U = array(data['quartic'])
    projected = W.conj().T@U@W
    E = np.zeros((len(roots), len(roots)))
    for i, (a, b) in enumerate(root_pairs):
        E[a, b] = E[b, a] = projected[i, i].real/(2*np.pi)
    metric = E/np.sqrt(np.outer(speeds, speeds))
    T, M = array(data['bulk_hopping']), array(data['bulk_onsite_including_field'])
    quadratic = []
    for r, u, speed in zip(roots, vectors, speeds):
        k = r['k']; H = T*np.exp(1j*k)+T.conj().T*np.exp(-1j*k)+M
        shift = float(np.vdot(u, H@u).real)
        quadratic.append(dict(k=k, full_finite_g_symbol_expectation=shift,
                              expectation_over_leading_speed=shift/speed,
                              full_symbol_null_residual=float(la.norm(H@u))))
    opposite = None
    if n == 2:
        a = root_pairs.index((0, 3)); b = root_pairs.index((1, 2))
        mismatch = roots[0]['k']+roots[3]['k']-roots[1]['k']-roots[2]['k']
        opposite = dict(outgoing=(0, 3), incoming=(1, 2),
            coefficient_per_lambda_squared=record(np.asarray(projected[a, b])),
            magnitude_per_lambda_squared=float(abs(projected[a, b])),
            momentum_mismatch=float((mismatch+np.pi) % (2*np.pi)-np.pi))
    return dict(scope='Bare empty-vacuum quartic projection only; higher-body sea contractions and lambda^4 terms omitted, so eta is not the complete matching budget.',
        normalization='H4=sum_(i<j,k<l) U_(ij,kl) c_i^dagger c_j^dagger c_l c_k; E_ab=U_projected_(ab,ab)/(2*pi), coefficients per lambda squared.',
        point=data['point'], root_pairs=root_pairs, projected_quartic=record(projected),
        bare_forward_matrix_per_lambda_squared=E.tolist(),
        bare_forward_relative_norm=float(la.norm(metric, 2)),
        bare_forward_relative_matrix=metric.tolist(),
        opposite_pair_quartet=opposite, finite_g_quadratic_at_leading_roots=quadratic,
        retained_higher_Fock_operator_norm=data['normal_ordered_norms']['higher'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--leading', type=Path, default=Path(__file__).with_name('leading_symbols.json'))
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    data = json.loads(args.input.read_text())
    leading = json.loads(args.leading.read_text())[data['point']]
    output = calculate(data, leading)
    args.output.write_text(json.dumps(output, indent=2)+'\n')
    print(json.dumps({key: output[key] for key in ('point', 'bare_forward_relative_norm', 'opposite_pair_quartet')}, indent=2))
