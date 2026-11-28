"""Retain finite conversion coefficients and distinguish vacuum/HF references."""
import json
import math
import time
import numpy as np
import scipy.linalg as la
from matching import HERE,from_record,matrix_record,physical_fermi_data,bounds
from vertices import bond_symbol,chiral_projection,hf_diagnostic


def main():
    start=time.monotonic()
    a=json.loads((HERE/'diagnostic.json').read_text())
    c=json.loads((HERE.parent/'channels/checks.json').read_text())
    T,M,F=[from_record(a[name]) for name in ('T_normalized','M_normalized','F_normalized')]
    n,s0=a['n'],a['s0']
    rows=[]
    for g in (.13,.0001):
        h=sum(g**(int(degree)-2)*from_record(part['quadratic'])/s0
              for degree,part in c['conversion'].items() if int(degree)>=4)
        U=sum(g**(int(degree)-2)*from_record(part['quartic'])/s0
              for degree,part in c['conversion'].items() if int(degree)>=4)
        tail=a['D']**(2*n+2)*g**16/(2*4**9*(1-g*g/4))
        dT,dM,_=bond_symbol(h,n)
        row={'g':g,'conversion_degree_retained':16,
             'vacuum_quadratic_correction_operator_norm_over_W':float(la.norm(h,2)),
             'quartic_pair_matrix_operator_norm_over_W':float(la.norm(U,2)),
             'analytic_full_two_cell_conversion_tail_bound_over_W':tail,
             'conversion_tail_scope':'Full two-cell operator remainder beyond g16; no CAR extraction or floating-point enclosure included.'}
        try:
            fg=physical_fermi_data(T+dT,M+dM,F)
            row['finite_g_vacuum_extracted_quadratic']=fg
            row['max_vacuum_quadratic_root_shift']=max(abs(x['k']-y['k']) for x,y in zip(a['roots'],fg['roots']))
            row['chiral_projection']=chiral_projection(U,fg,n)
        except ValueError as error:
            row['vacuum_quadratic_failure']=str(error)
        # First-order g4 contraction around the leading filled Fermi sea.
        h4=g*g*from_record(c['conversion']['4']['quadratic'])/s0
        U4=g*g*from_record(c['conversion']['4']['quartic'])/s0
        row['order_g_squared_combined_onebody_plus_HF']=hf_diagnostic(U4,T,M,F,a,h4)
        rows.append(row)

    # A conservative finite-order local-norm schedule, using the original
    # complete constants. The improved mixed-readout bound is recorded
    # separately, so it is not silently imported into the remainder theorem.
    n,D,q,zeta=a['n'],a['D'],a['q'],a['zeta']
    kappa=bounds.car_weight(n)
    g,lam=2.**-50,2.**-232
    chi=g*g*s0*a['epsilon']/q**2
    nf=bounds.normal_form_majorant(n,D,chi,kappa=kappa)
    fourth=bounds.explicit_fourth_bound(n,zeta,chi,kappa=kappa)
    I2=2*math.exp(2*kappa)*D**(2*n+2)*g*g/(16*(1-g*g/4))
    I4=2*fourth['total_local_strength_bound']*lam*lam/(g*g*s0)
    I5=2*nf['remainder_constant']*lam**3/(g*g*s0)
    theta=min(11/61,a['delta4']/100,1/(100*(1+math.log(1/min(a['delta4'],1)))))
    budget={'status':'Numerical arithmetic audit of finite-order sufficient local bounds; no interval root or all-scale RG certificate.',
            'g':g,'lambda':lam,'chi':chi,'hL':lam*lam*chi,
            'kappa_CAR':kappa,'analytic_radius':nf['analytic_radius'],
            'block_ground_radius':nf['block_ground_radius'],
            'conservative_I_over_W':{'conversion':I2,'fourth':I4,'unprojected_fifth_remainder':I5},
            'four_I_over_W_vmin':4*(I2+I4+I5)/a['vhat_min'],
            'diagnostic_theta':theta,
            'log10_smallest_site_velocity':math.log10((n+1)*lam*lam*g*g*s0*a['vhat_min']),
            'log10_hL':math.log10(lam*lam*chi),
            'all_coefficients_fixed_before_cell_count_limit':True,
            'missing_hypothesis':'Exact low-energy integration and all-scale RG control of the unprojected residual, dressed momenta and higher connected interactions.'}
    assert budget['four_I_over_W_vmin']<theta
    assert lam<min(nf['analytic_radius']/2,nf['block_ground_radius'],a['selector_lambda_sufficient_upper_bound'])
    bsum=n*(n+1)/(2*(1-q*q))+n*q*q/(1-q*q)**2
    budget['mixed_readout_old_bound']=fourth['mixed_readout_bound']
    budget['mixed_readout_endpoint_bound']=8*n*abs(chi)*zeta/3**2+4*zeta*abs(chi)*bsum/3
    out={'status':'Numerical finite-order fixed-n matching audit; no CFT claim',
         'point_source':'diagnostic.json','rows':rows,'conservative_local_budget':budget,
         'runtime_seconds':time.monotonic()-start}
    (HERE/'common_couplings.json').write_text(json.dumps(out,indent=2)+'\n')

    # The common machine-readable numerical target uses the smaller g.
    # The g=.13 data remain explicit in common_couplings.json as a failure
    # of the empty-vacuum quadratic reference, not a claimed 4-band member.
    g,lam=.0001,1e-7
    W=lam*lam*g*g*s0
    common={key:a[key] for key in ('status','n','q','w','D','eta','td','epsilon','Delta',
        'phiA','phiB','psiA','psiB','zeta','s0','T_normalized','M_normalized','F_normalized',
        'roots','delta2','delta4','vhat_min','vhat_max','velocity_ratio','normalization')}
    common['suggested_coefficients']={'g':g,'lambda':lam,'hL':W*a['epsilon']/q**2,
        'W':W,'v_min_cell_leading':W*a['vhat_min'],'v_min_site_leading':(n+1)*W*a['vhat_min'],
        'nu_head':1+q*q-(n+2)*(a['clock_energy']+1+q*q),'K':0,
        'status':'Fixed-coefficient finite-order diagnostic. Existing nonzero-port sector inequality applies. g16 vacuum quadratic has4 roots numerically; no all-scale IR certificate.'}
    common['selector_lambda_sufficient_upper_bound']=a['selector_lambda_sufficient_upper_bound']
    common['finite_g_vacuum_extracted_quadratic']=rows[1]['finite_g_vacuum_extracted_quadratic']
    common['finite_coefficient_validation']='Use literal local conversion coefficients with scalar subtracted. Ordinary double-precision full-H subtraction does not resolve these logical gaps.'
    common['retired_diagnostic']='g=.13 is retained only for coefficient-size/HF comparisons: its empty-vacuum extracted quadratic has fewer than4 unit-circle roots.'
    (HERE/'common_point.json').write_text(json.dumps(common,indent=2)+'\n')
    print(json.dumps({'budget':budget,'g_1e_minus4_root_shift':rows[1]['max_vacuum_quadratic_root_shift'],
                      'runtime_seconds':out['runtime_seconds']},indent=2))


if __name__=='__main__':
    main()
