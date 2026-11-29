"""Small post-fetch checks for the literal IAS n=3 coefficient calculation."""
import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import numpy as np
import bond7_background as bond


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('input', type=Path)
    ap.add_argument('--certificate', type=Path, default=Path(__file__).with_name('exact_seed7_n3.json'))
    ap.add_argument('--output', type=Path, default=Path(__file__).with_name('d7_n3_postcheck.json'))
    args = ap.parse_args()
    cert = json.loads(args.certificate.read_text())
    source = json.loads(args.input.read_text())[0]
    data = source['two_cell']
    assert data['n'] == 3 and data['code_count'] == 64
    exactT = np.array([[float(Fraction(x)) for x in row] for row in cert['T']])
    actualT = np.array(data['T_divided_by_alpha4']['real'])+1j*np.array(data['T_divided_by_alpha4']['imag'])
    T_resid = float(abs(exactT-actualT).max())
    assert T_resid < 1e-14
    assert not data['leaks']
    assert data['h2_gaussian_residual_over_T'] < 1e-10
    assert data['h4_full_fock_quartic_residual'] < 1e-14
    controls = cert['physical_controls_decimal']
    p = dict(Delta=(3-np.sqrt(5))/2, lam=1, g=1, mu=controls['mu'], eta=controls['eta'],
             kappaL=complex(*controls['kappaL']), kappaR=complex(*controls['kappaR']), zeta=0)
    local = bond.local_checks(p)
    assert local['charge_commutator_max'] == 0 and local['forbidden_count_violations'] == 0
    assert local['extra_diagonal_bond_matrix_units'] == 0
    W = np.array(data['h4_quartic']['real'])+1j*np.array(data['h4_quartic']['imag'])
    magnitudes = [abs(controls['mu']), abs(controls['mu']+controls['eta']),
                  abs(p['kappaL']), abs(p['kappaR'])]
    real_coefficients = [abs(controls['mu']), abs(controls['mu']+controls['eta']),
                         abs(p['kappaL'].real), abs(p['kappaL'].imag),
                         abs(p['kappaR'].real), abs(p['kappaR'].imag)]
    out = dict(input=str(args.input), input_sha256=hashlib.sha256(args.input.read_bytes()).hexdigest(),
               exact_scalar_T_vs_literal_residual=T_resid,
               exact_candidate_local_checks=local,
               literal_two_cell_code_count=data['code_count'],
               h2_gaussian_residual_over_T=data['h2_gaussian_residual_over_T'],
               h4_full_fock_quartic_residual=data['h4_full_fock_quartic_residual'],
               normalized_quartic_two_particle_operator_norm=float(np.linalg.norm(W,2)/data['alpha4']),
               normalized_quartic_norm_scope='Two-particle coefficient W after removing constant/quadratic pieces, divided by alpha_clock^4; not a many-cell interaction norm.',
               background_projection_residuals={key: row['full_fock_residual']
                                               for key,row in source['physical_background_projection'].items()},
               weak_complex_matrix_unit_magnitude_spread=max(magnitudes)/min(magnitudes),
               weak_real_Hermitian_basis_coefficient_spread=max(real_coefficients)/min(real_coefficients),
               coefficient_spread_scope='Only the weak controls after dividing by common tau; the complete microscopic hierarchy including g,lambda,K is not certified here.',
               optional_zeta='The pilot also tested WR1 projection. The certified candidate has zeta=0 and does not use that extra diagonal monomial.')
    args.output.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))


if __name__ == '__main__':
    main()
