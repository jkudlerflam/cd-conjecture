"""Compare literal three-cell spectra with the entire finite-g K2 Fock matrix.

This postprocessor does not solve a microscopic chain, drop interactions,
fit c, or assert that the finite-order model controls the infrared limit.
All three source records are required so phase and scalar conventions can
be verified rather than inferred from filenames.
"""
from __future__ import annotations
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
import argparse
import hashlib
import itertools
import json
from pathlib import Path
import numpy as np
import scipy.linalg as la

PHASE_CONVENTION = ('phiA=pi/(2*n), phiB=0, psiA=pi, psiB=pi/2; '
                    'ports exp(-i*pi/4),exp(+i*pi/4)')


def matrix(record):
    return np.array(record['real'], dtype=float)+1j*np.array(record['imaginary'], dtype=float)


def norm(A):
    return float(la.norm(A, 2))


def same_number(a, b, name, relative=2e-13):
    a, b = float(a), float(b)
    assert abs(a-b) <= relative*max(abs(a), abs(b), 1e-300), (name, a, b)
    return a


def verify(literal, effective, coefficient):
    assert literal['n'] == effective['parameters']['n'] == coefficient['parameters']['n'] == 2
    assert literal['cells'] == 3 and literal['boundary'] == 'periodic'
    assert literal['physical_d'] == coefficient['physical_dimension'] == 9
    assert literal['logical_fock_dimension'] == 64
    assert coefficient['phase_convention'] == PHASE_CONVENTION
    n = literal['n']
    expected = dict(phiA=np.pi/(2*n), phiB=0., psiA=np.pi, psiB=np.pi/2)
    for name, value in expected.items():
        actual = float(literal['parameters'][name])
        assert abs(np.angle(np.exp(1j*(actual-value)))) < 2e-14, (name, actual, value)
    parameters = {}
    for name in ('q', 'w', 'D', 'Delta', 'g', 'td', 'chi'):
        actual = literal['chi'] if name == 'chi' else literal['parameters'][name]
        same_number(actual, coefficient['parameters'][name], name)
        parameters[name] = same_number(actual, effective['parameters'][name], name)
    assert float(literal['parameters'].get('bias', 1.)) == 1.
    assert float(literal['parameters'].get('nu_head', 0.)) == 0.
    assert effective['fixed_coefficients_across_sizes']
    chain = [r for r in effective['rows'] if r['cells'] == 3]
    assert len(chain) == 1
    chain = chain[0]
    assert chain['logical_dimension'] == 64 and chain['physical_sites'] == 9
    actual_lambdas = sorted(float(r['lam']) for r in literal['rows'])
    effective_lambdas = sorted(float(r['lam']) for r in chain['physical_charge_gaps'])
    assert len(actual_lambdas) == len(effective_lambdas)
    for a, b in zip(actual_lambdas, effective_lambdas):
        same_number(a, b, 'lambda')
    return chain, dict(n=n, physical_d=9, cells=3, physical_sites=9,
                       parameters=parameters, phases=expected, lambdas=actual_lambdas,
                       phase_convention=PHASE_CONVENTION,
                       literal_head_coefficient=0.,
                       energy_reference='All literal energies subtract 3*e_v(n=2,q). '
                       'The common physical 3*nu_head adds the same scalar at this fixed size.')


def compare(literal, chain, factor):
    K2 = matrix(chain['matrix_K2_centered'])
    assert K2.shape == (64, 64)
    k_norm = norm(K2)
    assert norm(K2-K2.conj().T) < 1e-11*max(k_norm, 1e-300)
    assert abs(K2[0, 0]) < 1e-11*max(k_norm, 1e-300)
    scalar = float(chain['scalar_per_lambda_squared'])
    bits = list(itertools.product((0, 1), repeat=6))
    numbers = np.array([sum(b) for b in bits])
    leakage = max(norm(K2[np.ix_(numbers != N, numbers == N)]) for N in range(7))
    assert leakage < 1e-11*max(k_norm, 1e-300)
    result = []
    for row in literal['rows']:
        lam = float(row['lam'])
        same_number(row['hL'], lam*lam*literal['chi'], 'physical hL')
        exact = matrix(row['exact_polar_frame'])
        exact_scalar = float(exact[0, 0].real)
        assert abs(exact[0, 0].imag) < 1e-13
        centered = exact-exact_scalar*np.eye(64)
        reference = lam*lam*K2
        error = centered-reference
        raw_reference = reference+lam*lam*scalar*np.eye(64)
        largest_residual = float(row['max_eigenpair_residual'])
        # An explicitly labelled diagnostic tolerance, not an interval proof.
        roundoff = float(np.finfo(float).eps*max(norm(exact), norm(raw_reference)))
        tolerance = factor*max(largest_residual, roundoff)
        actual_blocks = {int(r['logical_particles']): r for r in row['charge_blocks']}
        for block in actual_blocks.values():
            assert block['raw_basis_min_singular_value'] > .5
            assert block['raw_basis_condition_number'] < 3.
            assert block['polished_all_orthonormality_error'] < 1e-11
            assert block['orthonormality_error'] < 1e-11
            assert block['polishing'] == 'QR of all requested count+1 vectors, Hermitian Rayleigh-Ritz, then trim'
        sector_rows = []
        exact_grounds, reference_grounds = [], []
        for N in range(7):
            inds = np.flatnonzero(numbers == N)
            exact_block = centered[np.ix_(inds, inds)]
            reference_block = reference[np.ix_(inds, inds)]
            xe, xu = la.eigh(exact_block)
            re, ru = la.eigh(reference_block)
            original = actual_blocks[N]
            assert original['code_states'] == len(inds)
            original_centered = np.array(original['energies'])-exact_scalar
            record_error = float(max(abs(xe-original_centered)))
            assert record_error <= max(tolerance, 1e-13*max(norm(exact), 1e-300)), (N, record_error, tolerance)
            xg, rg = xe-xe[0], re-re[0]
            exact_grounds.append(float(xe[0])); reference_grounds.append(float(re[0]))
            block_residual = float(original['max_residual'])
            gap_floor = factor*max(block_residual, roundoff)
            sector_rows.append(dict(logical_particles=N, physical_charge=2*N,
                code_states=len(inds), literal_states=original['literal_states'],
                exact_eigenvalues_above_vacuum=xe.tolist(),
                second_order_eigenvalues_above_vacuum=re.tolist(),
                exact_excitation_gaps=xg.tolist(), second_order_excitation_gaps=rg.tolist(),
                excitation_gap_differences=(xg-rg).tolist(),
                exact_gaps_above_diagnostic_resolution_floor=[bool(g > gap_floor) for g in xg],
                diagnostic_gap_floor=gap_floor, literal_eigenpair_residual=block_residual,
                recanonicalized_spectrum_difference=record_error,
                reference_matrix_eigenpair_residual=float(la.norm(reference_block@ru-ru*re)),
                raw_literal_orthonormality_error=float(original['raw_all_orthonormality_error']),
                raw_basis_min_singular_value=float(original['raw_basis_min_singular_value']),
                raw_basis_condition_number=float(original['raw_basis_condition_number']),
                polished_literal_orthonormality_error=float(original['polished_all_orthonormality_error']),
                rayleigh_ritz_max_eigenvalue_shift=float(original['rayleigh_ritz_max_eigenvalue_shift']),
                full_Fock_block_operator_error=norm(error[np.ix_(inds, inds)]),
                spectral_max_error=float(max(abs(xe-re))),
                minimum_code_overlap=float(original['min_code_overlap'])))
        actual_grounds = np.array(exact_grounds)
        predicted_grounds = np.array(reference_grounds)
        actual_charge_gaps = actual_grounds-min(actual_grounds)
        predicted_charge_gaps = predicted_grounds-min(predicted_grounds)
        min_overlap = min(r['minimum_code_overlap'] for r in sector_rows)
        record = dict(lam=lam, hL=row['hL'],
            exact_vacuum_scalar=exact_scalar,
            second_order_vacuum_scalar=lam*lam*scalar,
            scalar_error=exact_scalar-lam*lam*scalar,
            full_operator_error_including_scalar=norm(exact-raw_reference),
            vacuum_subtracted_full_Fock_operator_error=norm(error),
            vacuum_subtracted_error_over_lambda4=norm(error)/lam**4,
            complete_centered_spectrum_error=float(max(abs(la.eigvalsh(centered)-la.eigvalsh(reference)))),
            exact_nonscalar_norm=norm(centered), second_order_nonscalar_norm=norm(reference),
            largest_literal_eigenpair_residual=largest_residual,
            roundoff_scale_estimate=roundoff,
            diagnostic_resolution_factor=factor, diagnostic_comparison_floor=tolerance,
            matrix_error_above_diagnostic_floor=bool(norm(error) > tolerance),
            matrix_error_over_largest_eigenpair_residual=norm(error)/max(largest_residual, 1e-300),
            smallest_adjacent_literal_gap=float(row['smallest_adjacent_gap']),
            smallest_adjacent_gap_over_residual=float(row['smallest_adjacent_gap'])/max(largest_residual, 1e-300),
            min_auxiliary_gap=float(row['min_auxiliary_gap']), min_code_overlap=min_overlap,
            max_raw_eigenspace_gram_error=max(r['raw_literal_orthonormality_error'] for r in sector_rows),
            min_raw_eigenspace_singular_value=min(r['raw_basis_min_singular_value'] for r in sector_rows),
            max_raw_eigenspace_condition_number=max(r['raw_basis_condition_number'] for r in sector_rows),
            max_polished_eigenspace_gram_error=max(r['polished_literal_orthonormality_error'] for r in sector_rows),
            literal_ground_particle_number=int(np.argmin(actual_grounds)),
            second_order_ground_particle_number=int(np.argmin(predicted_grounds)),
            literal_charge_excitation_gaps=actual_charge_gaps.tolist(),
            second_order_charge_excitation_gaps=predicted_charge_gaps.tolist(),
            charge_excitation_gap_differences=(actual_charge_gaps-predicted_charge_gaps).tolist(),
            charge_sectors=sector_rows)
        result.append(record)
    scaling = []
    descending = sorted(result, key=lambda r: r['lam'], reverse=True)
    for a, b in zip(descending, descending[1:]):
        ea, eb = a['vacuum_subtracted_full_Fock_operator_error'], b['vacuum_subtracted_full_Fock_operator_error']
        ratio = a['lam']/b['lam']
        exponent = float(np.log(ea/eb)/np.log(ratio)) if ea > 0 and eb > 0 else None
        scaling.append(dict(larger_lambda=a['lam'], smaller_lambda=b['lam'],
            error_ratio=ea/eb if eb else None, observed_power=exponent,
            expected_leading_power=4,
            both_errors_above_diagnostic_floor=a['matrix_error_above_diagnostic_floor'] and b['matrix_error_above_diagnostic_floor']))
    return dict(full_Fock_K2_nonscalar_norm=k_norm, K2_charge_leakage=leakage,
                second_order_scalar_per_lambda_squared=scalar, rows=result, scaling=scaling)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--literal', type=Path, required=True)
    parser.add_argument('--effective', type=Path, required=True)
    parser.add_argument('--coefficient', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--resolution-factor', type=float, default=100.)
    args = parser.parse_args()
    assert args.resolution_factor >= 1
    literal = json.loads(args.literal.read_text())
    effective = json.loads(args.effective.read_text())
    coefficient = json.loads(args.coefficient.read_text())
    chain, checked = verify(literal, effective, coefficient)
    report = compare(literal, chain, args.resolution_factor)
    report.update(scope='Exact literal invariant even-token M3 sector compared with complete finite-g '
                  'port-second-order Fock Hamiltonian. No K4 completion, global-sector selection or CFT claim.',
                  verified_conventions=checked,
                  coefficient_decimal_precision=int(coefficient['dps']),
                  coefficient_quadratic_symbol=coefficient['quadratic_symbol'],
                  qualification='The full Fock comparison remains valid if the isolated quadratic symbol '
                  'loses roots. Resolution floors are diagnostics based on measured residuals, not rigorous intervals.',
                  input_sha256={str(path):hashlib.sha256(path.read_bytes()).hexdigest()
                                for path in (args.literal, args.effective, args.coefficient)})
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(dict(rows=[{k:r[k] for k in ('lam','vacuum_subtracted_full_Fock_operator_error',
          'vacuum_subtracted_error_over_lambda4','largest_literal_eigenpair_residual',
          'literal_ground_particle_number','second_order_ground_particle_number')}
          for r in report['rows']], scaling=report['scaling']), indent=2), flush=True)


if __name__ == '__main__':
    main()
