"""Independent finite-g K2 diagnostic for Team D's accessible n=2 point.

This parameter point is outside the all-n selector hypotheses. A K2
quartic tensor is an actual generated operator; an extracted quadratic
Fermi surface is not yet the interacting Fermi surface.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import json
import time
import numpy as np
import scipy.linalg as la
from matching import HERE,CONTRIB,load,model,response,matrix_record,physical_fermi_data
from vertices import bond_symbol,hermitian,chiral_projection,hf_diagnostic,complementary_quartets

cluster=load('d_diagnostic_cluster',CONTRIB/'markerless_uniform_matching_20261118/cluster.py')


def main():
    start=time.monotonic()
    n,chi=2,2.5e-9
    p=dict(q=.5,w=.8,D=1.,Delta=.5,g=.1,td=.01,
           phiA=np.pi/4,phiB=0.,psiA=np.pi,psiB=np.pi/2)
    ev,v,gamma=model.clock(n,p['q'])
    zeta=float((v[0]*v[-1])**2)
    T,M=response.coefficients(n,p['D'],p['w'],p['Delta']-ev,p['td'])
    scale=p['g']**2*zeta
    F=chi*np.diag(gamma)
    leading=physical_fermi_data(scale*T,scale*hermitian(M),F)
    c=cluster.Cluster(n,2,p)
    coefficients=c.coefficients(field_scale=0.)
    coefficient=hermitian(coefficients['K2'])
    fock=cluster.fock_extract(coefficient,2*n)
    # K2 above has NO field. The one-cell field is added only once here.
    Tg,Mg,Fg=bond_symbol(fock['quadratic'],n,F)
    finite=physical_fermi_data(Tg,Mg,Fg)
    U=hermitian(fock['quartic'])
    physical_carrier,_=response.carrier(n,p['D'],p['w'],p['Delta']-ev,p['td'])
    carrier_gap=float(min(la.eigvalsh(physical_carrier)))
    clock=-p['q']*(np.eye(n+1,k=1)+np.eye(n+1,k=-1))
    clock[0,0]=-1
    clock_gap=float(la.eigvalsh(clock)[1]-ev)
    quartic_norm=float(la.norm(fock['quartic_operator'],2))
    data={'status':'Numerical local finite-g K2 diagnostic. Not a selected-sector or CFT certificate.',
          'parameters':p,'n':n,'chi':chi,'hL_rule':'hL=lambda^2 chi, fixed lambda for every size',
          'trial_lambdas':[.1,.05],
          'normalization':'All energy/velocity coefficients in this file multiply lambda^2 unless explicitly labelled K4.',
          'zeta':zeta,'clock_energy':float(ev),'clock_vector':v.tolist(),
          'readout_profile':gamma.tolist(),'actual_clock_gap':clock_gap,
          'actual_g0_carrier_gap':carrier_gap,
          'finite_g_single_cell_gap_lower_bound':min(clock_gap,carrier_gap-abs(p['g'])),
          'charged_pair_gap_lower_bound':2*(carrier_gap-abs(p['g'])),
          'literal_two_cell_even_charge_states':len(c.states),
          'K2_antihermitian_operator_norm_before_symmetrization':float(la.norm(coefficients['K2']-coefficients['K2'].conj().T,2)),
          'leading_gaussian':leading,
          'finite_g_vacuum_extracted_quadratic':finite,
          'finite_g_T':matrix_record(Tg),'finite_g_M':matrix_record(Mg),'one_cell_F':matrix_record(Fg),
          'K2_scalar':float(fock['scalar'].real),
          'K2_quadratic_bond':matrix_record(fock['quadratic']),
          'K2_quartic_pair_indices':fock['pair_indices'],
          'K2_quartic_pair_tensor':matrix_record(U),
          'K2_quartic_full_Fock_operator_norm':quartic_norm,
          'K2_higher_full_Fock_operator_norm':float(la.norm(fock['higher'],2)),
          'quartic_operator_norm_over_smallest_quadratic_speed':quartic_norm/finite['vhat_min'],
          'largest_bare_to_finite_g_quadratic_root_shift':max(abs(a['k']-b['k']) for a,b in zip(leading['roots'],finite['roots'])),
          'chiral_projection':chiral_projection(U,finite,n),
          'first_order_HF_from_full_quartic':hf_diagnostic(U,Tg,Mg,Fg,finite),
          'warning':'The scalar is subtracted only within the selected sector. No defect or sector-selection energy is dropped.'}
    fourth={}
    for name,factor in [('port4',1.),('mixed',chi),('field2',chi*chi)]:
        part=cluster.fock_extract(hermitian(factor*coefficients[name]),2*n)
        fourth[name]={'includes_factor':factor,
                      'non_scalar_full_Fock_operator_norm':float(la.norm(factor*coefficients[name]-part['scalar']*np.eye(16),2)),
                      'quartic_full_Fock_operator_norm':float(la.norm(part['quartic_operator'],2)),
                      'higher_full_Fock_operator_norm':float(la.norm(part['higher'],2))}
    data['one_edge_K4_coefficients']=fourth
    data['marginal_all_distinct_quartet_mismatches']=complementary_quartets(finite)
    hf_roots=data['first_order_HF_from_full_quartic'].get('one_step_HF_quadratic_roots')
    if hf_roots:
        data['one_step_HF_marginal_all_distinct_quartet_mismatches']=complementary_quartets(hf_roots)
    data['one_edge_K4_scope']='K4 pieces multiply lambda^4. Connected three-cell and periodic winding pieces are not computed here and cannot be discarded.'
    data['runtime_seconds']=time.monotonic()-start
    (HERE/'d_team_point.json').write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps({key:data[key] for key in ('actual_clock_gap','actual_g0_carrier_gap',
          'finite_g_single_cell_gap_lower_bound','K2_quartic_full_Fock_operator_norm',
          'K2_higher_full_Fock_operator_norm','quartic_operator_norm_over_smallest_quadratic_speed',
          'largest_bare_to_finite_g_quadratic_root_shift','runtime_seconds')},indent=2))
    print('Bare delta4:',leading['delta4'],'finite-g extracted delta4:',finite['delta4'])
    print('Quartic forward eta:',data['chiral_projection']['relative_forward_operator_norm'])
    print('HF largest root shift:',data['first_order_HF_from_full_quartic']['largest_absolute_linear_root_shift'])


if __name__=='__main__':
    main()
