#!/usr/bin/env python3
"""Read-only independent validation of the archived n=3 IAS pilot."""
import csv
from fractions import Fraction
import hashlib
import json
from pathlib import Path


def main():
    here=Path(__file__).resolve().parent
    archived=here.parent/'data/d7_n3_pilot'
    source=archived/'full_fock7_n3.json'
    raw=json.loads(source.read_text())[0]
    r=raw['two_cell']
    symbolic=json.loads((here/'audit_n3_controls.json').read_text())
    exact=[[float(Fraction(x)) for x in row] for row in symbolic['T_exact']]
    actual=r['T_divided_by_alpha4']
    hopping_error=max(abs(actual['real'][i][j]-exact[i][j]) for i in range(3) for j in range(3))
    imaginary=max(abs(x) for row in actual['imag'] for x in row)
    onsite_max=max(abs(complex(r['mu']['real'][i][j],r['mu']['imag'][i][j])) for i in range(3) for j in range(3))
    solve_max=max(r['resolvent_solve_residuals'])
    assert r['basis_count']==9216 and r['code_count']==64 and r['excited_count']==4096
    assert not r['leaks']
    assert hopping_error<1e-15 and imaginary==0
    assert onsite_max/r['T_scale']<1e-12
    assert r['h2_gaussian_residual_over_T']<1e-12
    assert r['h4_full_fock_quartic_residual']/r['h4_quartic_max']<1e-12
    assert solve_max<1e-12
    assert r['code_orthogonality']<1e-12 and r['code_eigen_residual']<1e-12
    assert not any(r['odd_order_maxima'].values())
    projection=max(value['full_fock_residual'] for value in raw['physical_background_projection'].values())
    assert projection<1e-12
    assert not any(value['leakage_count'] for value in raw['physical_background_projection'].values())
    accounting=list(csv.DictReader((archived/'accounting.psv').open(),delimiter='|'))
    job=next(row for row in accounting if row['JobIDRaw']=='17797354')
    assert job['State']=='COMPLETED' and job['ExitCode']=='0:0'
    out=dict(
        scope='Independent read-only comparison of archived literal n=3 formal coefficients with exact scalar T',
        job_id=job['JobIDRaw'],allocation_state=job['State'],exit_code=job['ExitCode'],
        alloc_cpus=job['AllocCPUS'],requested_memory=job['ReqMem'],elapsed=job['Elapsed'],
        archived_result='contrib/unbounded_smaller_d_20261128/data/d7_n3_pilot/full_fock7_n3.json',
        archived_result_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        exact_T_matching_max=hopping_error,combined_onsite_max=onsite_max,
        combined_onsite_over_T=onsite_max/r['T_scale'],
        full64_Fock_K2_residual=r['h2_gaussian_residual'],
        full64_Fock_K4_residual=r['h4_full_fock_quartic_residual'],
        resolvent_solve_max=solve_max,background_projection_max=projection,
        bare_no_background_root_count=r['zero_field_fermi_points'],
        coefficient_convention='lam=g=1 are differentiation units, not a finite-coupling CFT point',
    )
    encoded=json.dumps(out,indent=2)+'\n'
    (here/'audit_n3_ias.json').write_text(encoded)
    print(encoded,end='')


if __name__=='__main__':main()
