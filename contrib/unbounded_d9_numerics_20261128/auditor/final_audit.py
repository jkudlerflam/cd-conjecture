"""Independent standard-library verification of the final stored IAS data.

Small <=20x20 matrix powers bound each Hermitian discrepancy norm via
Schatten norms. No original solver or postprocessing code is imported.
Bounds are numerical algebra checks, not interval arithmetic certificates.
"""
from fractions import Fraction as F
import hashlib
import itertools
import json
import math
from pathlib import Path

BASE=Path(__file__).resolve().parents[1]


def matrix(record):
    return [[complex(float(a),float(b)) for a,b in zip(ar,br)]
            for ar,br in zip(record['real'],record['imaginary'])]


def norm_bounds(H):
    d=len(H); scale=max((abs(x) for row in H for x in row),default=0.)
    if scale==0:return [0.,0.]
    A=[[x/scale for x in row] for row in H]
    G=[[sum(A[k][i].conjugate()*A[k][j] for k in range(d))
        for j in range(d)] for i in range(d)]
    logscale=0.; power=1
    # For positive G, tr(G^p)/d <= lambda_max(G)^p <= tr(G^p).
    for _ in range(12):
        G=[[sum(G[i][k]*G[k][j] for k in range(d)) for j in range(d)] for i in range(d)]
        largest=max(abs(x) for row in G for x in row)
        G=[[x/largest for x in row] for row in G]
        logscale=2*logscale+math.log(largest);power*=2
    trace=sum(G[i][i].real for i in range(d))
    upper=scale*math.exp((logscale+math.log(trace))/(2*power))
    lower=upper/math.exp(math.log(d)/(2*power))
    return [lower,upper]


def main():
    paths={name:BASE/'data'/folder/file for name,folder,file in (
        ('literal','m3','ring_three_cell.json'),
        ('comparison','m3','three_cell_comparison.json'),
        ('independent_open','m3','resolvable_open_audit.json'),
        ('fixed_roots','m3','fixed_roots.json'),
        ('pair','precision','resolvable_80.json'),
        ('chain','precision','effective_chain.json'))}
    data={name:json.loads(path.read_text()) for name,path in paths.items()}
    literal=data['literal']; reference=next(r for r in data['chain']['rows'] if r['cells']==3)
    K=matrix(reference['matrix_K2_centered'])
    assert literal['literal_states']==84672 and literal['logical_fock_dimension']==64
    assert literal['physical_d']==9 and literal['physical_interior_sites']==9
    assert literal['physical_code_gram_error']<1e-12
    bits=list(itertools.product((0,1),repeat=6))
    out=dict(scope='Final independently recomputed finite-sector diagnostics; no global tiling/CFT claim',
             input_hashes={str(path.relative_to(BASE)):hashlib.sha256(path.read_bytes()).hexdigest()
                           for path in paths.values()},rows=[])
    for row in literal['rows']:
        lam=row['lam'];exact=matrix(row['exact_polar_frame']);vacuum=exact[0][0]
        discrepancy=[[exact[i][j]-(vacuum if i==j else 0)-lam*lam*K[i][j]
                      for j in range(64)] for i in range(64)]
        bounds=[]; counts=[]; grounds=[]
        for block in row['charge_blocks']:
            number=block['logical_particles'];count=math.comb(6,number)
            assert block['code_states']==count and len(block['energies'])==count
            assert block['polishing']=='QR of all requested count+1 vectors, Hermitian Rayleigh-Ritz, then trim'
            assert block['raw_basis_min_singular_value']>.99
            assert block['raw_basis_condition_number']<1.01
            assert block['polished_all_orthonormality_error']<1e-12
            assert block['orthonormality_error']<1e-12
            assert 0<block['min_code_overlap']<=1+1e-12
            assert block['max_residual']<1.1e-14
            indices=[j for j,b in enumerate(bits) if sum(b)==number]
            bounds.append(norm_bounds([[discrepancy[i][j] for j in indices] for i in indices]))
            counts.append(count);grounds.append(min(block['energies']))
        assert sum(counts)==64
        assert sum(x['literal_states'] for x in row['charge_blocks'])+sum(
            x['literal_states'] for x in row['no_code_charge_blocks'])==84672
        lower=max(x[0] for x in bounds);upper=max(x[1] for x in bounds)
        reported=next(r for r in data['comparison']['rows'] if r['lam']==lam)
        claimed=reported['vacuum_subtracted_full_Fock_operator_error']
        assert lower*(1-1e-5)<=claimed<=upper*(1+1e-5)
        gaps=[x-min(grounds) for x in grounds]
        gap_error=max(abs(x-y) for x,y in zip(gaps,reported['literal_charge_excitation_gaps']))
        assert gap_error<1e-15
        residual=max(b['max_residual'] for b in row['charge_blocks'])
        delta=F(7329,43670);hL=F(str(lam))**2/F(400000000)
        rigorous_floor=delta-F(99,70)*F(str(lam))-6*hL
        assert rigorous_floor>0
        out['rows'].append(dict(lam=lam,recovered_states=sum(counts),charge_counts=counts,
             discrepancy_norm_numerical_Schatten_bounds=[lower,upper],
             reported_operator_norm=claimed,charge_gap_recomputation_error=gap_error,
             largest_raw_Gram_error=max(b['raw_all_orthonormality_error'] for b in row['charge_blocks']),
             largest_polished_Gram_error=max(b['polished_all_orthonormality_error'] for b in row['charge_blocks']),
             smallest_raw_basis_singular_value=min(b['raw_basis_min_singular_value'] for b in row['charge_blocks']),
             largest_raw_basis_condition=max(b['raw_basis_condition_number'] for b in row['charge_blocks']),
             largest_retained_eigenpair_residual=residual,
             minimum_code_overlap=min(b['min_code_overlap'] for b in row['charge_blocks']),
             smallest_adjacent_gap=row['smallest_adjacent_gap'],
             smallest_adjacent_gap_over_residual=row['smallest_adjacent_gap']/residual,
             literal_ground_particle_number=grounds.index(min(grounds)),
             physical_selected_full_band_gap_rational_lower=str(rigorous_floor)))
    a,b=out['rows']
    ratio=a['reported_operator_norm']/b['reported_operator_norm']
    out['scaling']=dict(independently_recomputed_error_ratio=ratio,
                       independently_recomputed_exponent=math.log(ratio)/math.log(a['lam']/b['lam']),
                       exponent_bounds_from_independent_norm_powers=[
                        math.log(a['discrepancy_norm_numerical_Schatten_bounds'][0]/b['discrepancy_norm_numerical_Schatten_bounds'][1])/math.log(2),
                        math.log(a['discrepancy_norm_numerical_Schatten_bounds'][1]/b['discrepancy_norm_numerical_Schatten_bounds'][0])/math.log(2)])
    independent=data['independent_open']['cluster'];A=matrix(independent['K2']);B=matrix(data['pair']['matrix_K2'])
    gamma=list(map(float,data['pair']['metadata']['gamma']));chi=float(data['pair']['parameters']['chi'])
    bits4=list(itertools.product((0,1),repeat=4));errors=[]
    for i,j in itertools.product(range(16),repeat=2):
        field=chi*sum(gamma[k%2]*bits4[i][k] for k in range(4)) if i==j else 0
        errors.append(abs(A[i][j]-field-B[i][j]))
    assert max(errors)<1e-15
    out['independent_literal_vs_mp_pair']=dict(maximum_full_Fock_entry_difference=max(errors),
          Frobenius_difference_upper_bound=math.sqrt(sum(x*x for x in errors)),
          field_subtraction='chi sum_{cell,i} gamma_i n_(cell,i); no fitted scalar',
          independent_source='auditor/independent_audit.py with alternate physical basis and literal rules')
    saved=json.loads((BASE.parent/'markerless_all_n_20261118'/'checks.json').read_text())['high_precision_roots']
    fixed=data['fixed_roots'];assert fixed['passed']
    for old,new in zip(saved['checks'],fixed['result']['checks']):
        assert old['roots']==new['roots'] and old['delta4']==new['delta4']
    out['fixed_prior_roots']=dict(passed=True,every_printed_root_and_delta4_exactly_matches_saved=True,
                                   actual_mpmath_version=fixed['mpmath_version'])
    out['audit_status']='PASS at declared finite-sector scope; all internal tiny spacings are not certified'
    target=Path(__file__).with_name('final_audit.json');target.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))


if __name__=='__main__':main()
