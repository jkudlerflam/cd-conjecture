"""Full-Fock postprocessing of Team D's existing literal M3 IAS run.

Only small saved matrices are processed. No microscopic solve or IAS job
is launched. Matrix Richardson estimates are diagnostics; two lambda
values alone do not supply a controlled sixth-order remainder bound.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import argparse
import hashlib
import json
from pathlib import Path
import time
import numpy as np
import scipy.linalg as la
from matching import HERE,CONTRIB,load,matrix_record


def matrix(record):
    return np.array(record['real'],float)+1j*np.array(record['imaginary'],float)


def center(A):
    return A-A[0,0]*np.eye(len(A))


def norm(A):
    return float(la.norm(A,2))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--input-dir',type=Path,default=HERE/'threecell_inputs/polished_job17797422')
    parser.add_argument('--exact-k4',type=Path)
    parser.add_argument('--exact-k4-key',default='ring_K4')
    args=parser.parse_args()
    start=time.monotonic()
    directory=args.input_dir.resolve()
    paths=[directory/name for name in ('ring_three_cell.json','effective_chain.json','resolvable_80.json')]
    literal,effective,coefficient=[json.loads(path.read_text()) for path in paths]
    verify=load('threecell_original_verifier',CONTRIB/'unbounded_d9_numerics_20261128/literal/compare_three_cell.py')
    chain,conventions=verify.verify(literal,effective,coefficient)
    K2=matrix(chain['matrix_K2_centered'])
    assert K2.shape==(64,64) and norm(K2-K2.conj().T)<1e-20
    v2=float(coefficient['quadratic_symbol']['min_abs_slope_per_lambda_squared'])
    rows=sorted(literal['rows'],key=lambda row:row['lam'],reverse=True)
    assert len(rows)==2 and rows[0]['lam']==2*rows[1]['lam']
    raw_qa={'input':str(paths[0]),'input_sha256':hashlib.sha256(paths[0].read_bytes()).hexdigest(),
            'rows':[],'accepted':True}
    for row in rows:
        missing=any('polished_all_orthonormality_error' not in b for b in row['charge_blocks'])
        worst=max(b['orthonormality_error'] for b in row['charge_blocks'])
        accepted=not missing and worst<1e-11
        raw_qa['rows'].append({'lambda':row['lam'],'worst_low_basis_Gram_error':worst,
                              'missing_explicit_Rayleigh_Ritz_polishing_record':missing,'accepted':accepted})
        raw_qa['accepted'] &= accepted
    if not raw_qa['accepted']:
        raw_qa['reason']='A unitary polar matrix does not repair a nonorthonormal Ritz eigenbasis. Canonical K4 comparison requires the corrected QR/Rayleigh-Ritz run.'
        (HERE/'threecell_rejected_raw_audit.json').write_text(json.dumps(raw_qa,indent=2)+'\n')
        raise ValueError(raw_qa['reason'])
    results=[]
    R=[]
    H=[]
    for row in rows:
        lam=float(row['lam'])
        raw=matrix(row['exact_polar_frame'])
        h=center(raw)
        H.append(h)
        error=h-lam**2*K2
        R.append(error/lam**4)
        residual=float(row['max_eigenpair_residual'])
        residual_fro=sum(sum(x*x for x in b['eigensolver_residuals']) for b in row['charge_blocks'])**.5
        for b in row['charge_blocks']:
            assert b['polished_all_orthonormality_error']<1e-11
            assert b['polishing']=='QR of all requested count+1 vectors, Hermitian Rayleigh-Ritz, then trim'
        result={'lambda':lam,'full_Fock_dimension':64,'physical_slow_cell_speed':lam**2*v2,
                'vacuum_scalar':float(raw[0,0].real),
                'K2_error_full_centered_operator_norm':norm(error),
                'K2_error_over_physical_slow_speed':norm(error)/(lam**2*v2),
                'R_lambda_operator_norm':norm(R[-1]),
                'maximum_eigenpair_residual':residual,
                'combined_eigenpair_residual_Frobenius_bound':residual_fro,
                'smallest_adjacent_literal_gap':row['smallest_adjacent_gap'],
                'measured_auxiliary_gap':row['min_auxiliary_gap'],
                'minimum_code_overlap_squared':min(b['min_code_overlap'] for b in row['charge_blocks']),
                'maximum_polar_unitarity_error':max(b['polar_unitarity_error'] for b in row['charge_blocks']),
                'Team_D_empirical_centered_matrix_floor_100_maxres':100*residual,
                'empirical_floor_scope':'A numerical diagnostic, not a proven canonical-matrix or analytic-Hamiltonian error bound.'}
        results.append(result)
    large=rows[0]['lam']
    K4hat=(4*R[1]-R[0])/3
    K6hat=4*(R[0]-R[1])/(3*large**2)
    exact=None
    if args.exact_k4:
        args.exact_k4=args.exact_k4.resolve()
        if args.exact_k4.suffix=='.npz':
            with np.load(args.exact_k4) as source:
                exact=center(source[args.exact_k4_key])
        else:
            source=json.loads(args.exact_k4.read_text())
            exact=center(matrix(source[args.exact_k4_key]))
        assert exact.shape==(64,64)
        paths.append(args.exact_k4)
        for result,h in zip(results,H):
            lam=result['lambda']
            remainder=h-lam**2*K2-lam**4*exact
            error=norm(remainder)
            floor=result['Team_D_empirical_centered_matrix_floor_100_maxres']
            result.update({'K2_K4_error_full_centered_operator_norm':error,
                           'K2_K4_error_over_physical_slow_speed':error/(lam**2*v2),
                           'K2_K4_error_over_lambda6':error/lam**6,
                           'K2_K4_error_over_empirical_floor':error/floor,
                           'diagnostic_lambda6_coefficient_interval_using_floor':[max(0,error-floor)/lam**6,(error+floor)/lam**6]})

    # Algebraic error propagation is conditional on actual matrix-error
    # bounds. Choosing residual multiples does NOT prove those hypotheses.
    conditional=[]
    K2round=64*np.finfo(float).eps*norm(K2)
    for factor in (1,100):
        raw_errors=[factor*r['maximum_eigenpair_residual'] for r in results]
        centered_errors=[2*e for e in raw_errors]
        e_large,e_small=centered_errors
        k4_error=(e_large+64*e_small)/(3*large**4)+5*K2round/large**2
        k6_error=4*(e_large+16*e_small)/(3*large**6)+4*K2round/large**4
        conditional.append({'assumed_raw_matrix_error_multiple_of_max_residual':factor,
            'assumed_raw_matrix_errors':raw_errors,'centered_matrix_errors_at_most_twice_raw':centered_errors,
            'assumed_K2_rounding_bound':K2round,'K4_estimator_error_from_input_errors':k4_error,
            'K6_estimator_error_from_input_errors':k6_error,
            'qualification':'Conditional error algebra only. A measured Ritz residual is not by itself this raw canonical-matrix error bound; truncation errors remain separate.'})

    manifest=json.loads((directory/'manifest.json').read_text())
    accounting=(directory/'accounting.psv').read_text().splitlines()
    account=dict(zip(accounting[0].split('|'),accounting[1].split('|')))
    assert account['State']=='COMPLETED' and account['ExitCode']=='0:0'
    out={'status':'Small-matrix postprocessing of a completed IAS literal M3 run; no new many-body solve or CFT claim.',
         'input_run':manifest['run'],'job_id':int(account['JobIDRaw']),
         'verified_accounting':account,'canonical_frame_input_QA':raw_qa,
         'verified_conventions':conventions,
         'normalization':'Physical cell velocities; positive-overlap polar frame against the same orthonormal 64-state code; each matrix centered by its own vacuum entry.',
         'slow_slope_per_lambda_squared':v2,'rows':results,
         'Richardson':{'lambda_large':large,'lambda_small':large/2,
            'formula_K4':'(4 R(lambda/2)-R(lambda))/3, R(lambda)=[Hc(lambda)-lambda^2 K2c]/lambda^4',
            'formula_K6':'4 [R(lambda)-R(lambda/2)]/(3 lambda^2)',
            'R_matrix_difference_norm':norm(R[0]-R[1]),
            'K4_estimator_norm':norm(K4hat),'K6_estimator_norm':norm(K6hat),
            'K4_estimator':matrix_record(K4hat),'K6_estimator':matrix_record(K6hat),
            'truncation_scope':'If Hc=lambda^2K2c+lambda^4K4c+lambda^6K6c+lambda^8K8c+..., K4hat=K4c-lambda^4 K8c/4+..., K6hat=K6c+5lambda^2 K8c/4+.... Two samples do not bound the omitted coefficients.',
            'input_error_propagation':conditional},
         'boundary_scope':'M3 has no connected three-edge port word through order4; nevertheless its full ring norm is not a thermodynamic local-interaction norm. Use the separate edge/wedge decomposition for that budget.',
         'input_sha256':{str(path.relative_to(CONTRIB.parent)):hashlib.sha256(path.read_bytes()).hexdigest() for path in paths},
         'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         'runtime_seconds':time.monotonic()-start}
    if exact is not None:
        out['exact_K4_comparison']={'source':str(args.exact_k4),
             'centered_ring_K4_norm':norm(exact),
             'Richardson_minus_exact_K4_norm':norm(K4hat-exact),
             'R_lambda_minus_exact_K4_norms':[norm(r-exact) for r in R],
             'scope':'Exact finite-order coefficient formula evaluated numerically; connected decomposition and coefficient roundoff checked separately.'}
    (HERE/'threecell_budget.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'rows':results,'K4hat_norm':norm(K4hat),'K6hat_norm':norm(K6hat),
                      'exact_K4_comparison':out.get('exact_K4_comparison')},indent=2))


if __name__=='__main__':
    main()
