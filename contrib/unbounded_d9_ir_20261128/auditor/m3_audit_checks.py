"""Independent small-cluster checks of the complete M3 fourth-order formula.

Full literal checks use n=1 only (3136 states); n=2 uses a complete
two-cell 2448-state resolvent plus 64-state physical tensor embeddings.
No full n=2 M3 inverse or eigenspectrum is computed on the Mac.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'

from hashlib import sha256
from fractions import Fraction
import importlib.util
from itertools import product, combinations
import json
from pathlib import Path
from time import monotonic

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
from scipy.sparse.linalg import splu

HERE=Path(__file__).resolve().parent
CONTRIB=HERE.parents[1]


def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    module=importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


cluster=load('audit_m3_cluster',CONTRIB/'markerless_uniform_matching_20261118/cluster.py')
literal=load('audit_m3_literal',CONTRIB/'unbounded_d9_numerics_20261128/literal/finite_cluster.py')


def record(x):
    x=np.asarray(x)
    return dict(real=x.real.tolist(),imaginary=x.imag.tolist())


def center(a): return a-a[0,0]*np.eye(len(a))
def anti(a,b): return a@b+b@a


def embed(a,sites,cells,local):
    """Oriented physical bit tensor embedding, including a wrapping edge."""
    words=list(product(range(local),repeat=cells))
    indices={w:i for i,w in enumerate(words)}
    out=np.zeros((len(words),len(words)),complex)
    target_words=list(product(range(local),repeat=len(sites)))
    for col,w in enumerate(words):
        source=0
        for site in sites: source=source*local+w[site]
        for dest,target in enumerate(target_words):
            new=list(w)
            for site,value in zip(sites,target): new[site]=value
            out[indices[tuple(new)],col]+=a[dest,source]
    return out


def clock(n,q):
    h=-q*(np.eye(n+1,k=1)+np.eye(n+1,k=-1));h[0,0]=-1
    e,u=la.eigh(h);v=u[:,0]*np.sign(u[0,0]);alpha=v[0]*v[n]
    r=(u[:,1:]/(e[1:]-e[0]))@u[:,1:].T
    trace=float(sum(1/(e[1:]-e[0])))
    endpoint=float(r[0,n]/alpha)
    assert abs(endpoint+trace)<1e-12
    sources=np.column_stack([v*(np.arange(n+1)>i) for i in range(n)])
    covariance=sources.T@r@sources
    bits=list(product((0,1),repeat=n))
    field2=np.diag([-np.asarray(b)@covariance@np.asarray(b) for b in bits])
    return dict(e=float(e[0]),v=v,alpha=alpha,r=-trace,
                endpoint_ratio=endpoint,cofactor_error=abs(endpoint+trace),field2=field2)


def inverse(H0,P):
    pp=P@P.conj().T
    lu=splu((H0+pp).tocsc())
    def R(x):
        x=x.toarray() if sp.issparse(x) else x
        return lu.solve(x)-P@(P.conj().T@x)
    return R


def pair_data(n,p):
    c=cluster.Cluster(n,2,p)
    P=c.P; R=c.R;vp=(c.V@P).toarray();x=R(vp)
    b=vp.conj().T@x;a=x.conj().T@x
    y=c.V@x; fp=(c.F@P).toarray();z=R(fp);f0=P.conj().T@fp
    port4=-y.conj().T@R(y)+anti(a,b)/2
    mixed=x.conj().T@(c.F@x)+z.conj().T@(c.V@x)+x.conj().T@(c.V@z)-anti(a,f0)/2
    field2=-fp.conj().T@z
    return dict(B=b,A=a,port4=port4,mixed=mixed,field2=field2,
                literal_states=len(c.states))


def reduced_k4(n,p,chi,edges):
    pair=pair_data(n,p);cd=clock(n,p['q']);local=2**n
    a=[embed(pair['A'],e,3,local) for e in edges]
    b=[embed(pair['B'],e,3,local) for e in edges]
    connected=[]
    total=sum((embed(pair['port4']+chi*pair['mixed'],e,3,local) for e in edges),
              np.zeros((local**3,local**3),complex))
    for left,right in combinations(range(len(edges)),2):
        if not set(edges[left]).intersection(edges[right]): continue
        c=-cd['r']*anti(b[left],b[right])+anti(a[left],b[right])/2+anti(a[right],b[left])/2
        connected.append(c);total+=c
    field=sum((embed(cd['field2'],(site,),3,local) for site in range(3)),np.zeros_like(total))
    total+=chi*chi*field
    pair_field_expected=np.kron(cd['field2'],np.eye(local))+np.kron(np.eye(local),cd['field2'])
    assert la.norm(pair['field2']-pair_field_expected)<1e-12
    return total,dict(pair=pair,clock=cd,connected=connected,field=field)


def canonical4_from_wave(H0,V,F,P):
    """Independent intermediate-normalization recursion, then metric lift."""
    R=inverse(H0,P);p=P.toarray();omega=[p]
    energies=[np.zeros((p.shape[1],p.shape[1]),complex)]
    for degree in range(1,5):
        rhs=V@omega[degree-1]
        if degree>=2:rhs+=F@omega[degree-2]
        energies.append(p.conj().T@rhs)
        for old in range(1,degree):rhs-=omega[old]@energies[degree-old]
        omega.append(-R(rhs))
    metric=omega[1].conj().T@omega[1]
    k4=energies[4]+(metric@energies[2]-energies[2]@metric)/2
    return energies[2],k4,float(la.norm(energies[3],2))


def full_n1_checks():
    n=1;chi=.2
    p=dict(q=.21,w=.4,D=2.,Delta=3.,g=.13,td=.08,
           phiA=np.pi/2,phiB=0.,psiA=np.pi,psiB=np.pi/2)
    open_cluster=cluster.Cluster(n,3,p)
    rows=[]
    for periodic in (False,True):
        edges=[(0,1),(1,2)]+([(2,0)] if periodic else [])
        if periodic:
            states,h0raw=literal.literal_periodic(n,3,dict(p,lam=0.,hL=0.))
            _,h1=literal.literal_periodic(n,3,dict(p,lam=1.,hL=0.),states)
            ev,v,gamma,bits,P=literal.code(n,3,states,p)
            H0=h0raw-3*ev*sp.eye(len(states),format='csc');V=h1-h0raw
            F=chi*sp.diags([sum(x==cluster.model.IDX['L1'] for x in s[0]) for s in states],dtype=float)
        else:
            H0,V,P=open_cluster.H0,open_cluster.V,open_cluster.P
            F=chi*open_cluster.F;states=open_cluster.states
        k2,full,odd=canonical4_from_wave(H0,V,F,P)
        reduced,data=reduced_k4(n,p,chi,edges)
        error=float(la.norm(full-reduced,2))
        centered_error=float(la.norm(center(full)-center(reduced),2))
        assert error<1e-12 and odd<1e-15
        # For a Hermitian nonzero V, V^3=2V proves ||V||=sqrt(2).
        cubic=V@V@V-2*V
        cubic_error=max(abs(cubic.data),default=0.)
        assert cubic_error<1e-14
        pair=data['pair'];local=2**n
        all_pair=sum((embed(pair['port4']+chi*pair['mixed']+chi*chi*pair['field2'],e,3,local)
                      for e in edges),np.zeros_like(full))
        incidence=np.bincount([s for e in edges for s in e],minlength=3)
        field_overcount=sum(((incidence[s]-1)*embed(data['clock']['field2'],(s,),3,local)
                             for s in range(3)),np.zeros_like(full))
        inclusion=full-all_pair+chi*chi*field_overcount
        expected=sum(data['connected'],np.zeros_like(full))
        inclusion_error=float(la.norm(inclusion-expected,2))
        assert inclusion_error<1e-12
        rows.append(dict(periodic=periodic,n=n,literal_states=len(states),chi=chi,
                full_K4_norm=float(la.norm(full,2)),centered_K4_norm=float(la.norm(center(full),2)),
                full_wave_vs_pair_reduction_error=error,centered_error=centered_error,
                odd_third_order_norm=odd,V_cubic_identity_max_error=float(cubic_error),
                field_corrected_inclusion_exclusion_error=inclusion_error,
                field_overcount_if_uncorrected=float(la.norm(chi*chi*field_overcount,2))))
    return rows


def return_words():
    result=[]
    for edges in [[(0,1),(1,2)],[(0,1),(1,2),(2,0)]]:
        rows=[]
        for order in range(1,7):
            allowed=[]
            for word in product(range(len(edges)),repeat=order):
                status=[0,0,0]
                for edge in word:
                    i,j=edges[edge]
                    if status[i]!=status[j]:break
                    status[i]^=1;status[j]^=1
                else:
                    if not any(status):allowed.append(word)
            paired=all(all(w[j]==w[j+1] for j in range(0,order,2)) for w in allowed)
            all_edges=[w for w in allowed if len(set(w))==len(edges)]
            assert paired
            rows.append(dict(order=order,count=len(allowed),all_edges_count=len(all_edges),
                              sample_all_edges=list(all_edges[0]) if all_edges else None))
        result.append(dict(edges=edges,orders=rows))
    return result


def n1_sixth_wrapping():
    """Actual all-three-edge coefficient via canonical sixth-order algebra."""
    n=1;p=dict(q=.21,w=.4,D=2.,Delta=3.,g=.13,td=.08,
        phiA=np.pi/2,phiB=0.,psiA=np.pi,psiB=np.pi/2)
    states,h0raw=literal.literal_periodic(n,3,dict(p,lam=0.,hL=0.))
    ev,v,gamma,bits,P=literal.code(n,3,states,p)
    H0=h0raw-3*ev*sp.eye(len(states),format='csc')
    ports=[]
    for edge in range(3):
        _,h=literal.literal_periodic(n,3,dict(p,lam=1.,hL=0.),states,{edge})
        ports.append(h-h0raw)
    R=inverse(H0,P);pc=P.toarray();dim=pc.shape[1]
    matrices={};hermiticity=[];odd=[]
    for size in (1,2,3):
        for subset in combinations(range(3),size):
            V=sum((ports[e] for e in subset),sp.csc_matrix(H0.shape))
            omega=[pc];energies=[np.zeros((dim,dim),complex)]
            for degree in range(1,7):
                rhs=V@omega[degree-1]
                energies.append(pc.conj().T@rhs)
                for old in range(1,degree):rhs-=omega[old]@energies[degree-old]
                omega.append(-R(rhs))
            m2=omega[1].conj().T@omega[1]
            m4=omega[1].conj().T@omega[3]+omega[2].conj().T@omega[2]+omega[3].conj().T@omega[1]
            e2,e4,e6=energies[2],energies[4],energies[6]
            k6=(e6+(m2@e4-e4@m2)/2+(m4@e2-e2@m4)/2
                 -(m2@m2@e2)/8+3*(e2@m2@m2)/8-(m2@e2@m2)/4)
            matrices[subset]=k6
            hermiticity.append(la.norm(k6-k6.conj().T,2))
            odd.extend([la.norm(energies[3],2),la.norm(energies[5],2)])
    wrapping=matrices[(0,1,2)].copy()
    for subset,mat in matrices.items():
        if len(subset)==2:wrapping-=mat
        elif len(subset)==1:wrapping+=mat
    centered=center(wrapping)
    assert max(hermiticity)<1e-12 and max(odd)<1e-15
    assert la.norm(wrapping,2)>1e-8
    # This explicit member also resolves a nonconstant six-port wrapping term.
    assert la.norm(centered,2)>100*max(max(hermiticity),1e-18)
    return dict(n=n,parameters=p,chi=0.,literal_states=len(states),
                construction='K6(abc)-K6(ab)-K6(ac)-K6(bc)+K6(a)+K6(b)+K6(c)',
                full_wrapping_norm=float(la.norm(wrapping,2)),
                vacuum_scalar=record(wrapping[0,0]),
                centered_wrapping_norm=float(la.norm(centered,2)),
                max_canonical_hermiticity_error=float(max(hermiticity)),
                max_odd_coefficient_norm=float(max(odd)),
                centered_wrapping_matrix=record(centered),
                scope='numerical nonzero lambda6 wrapping witness at n1; no value or nonvanishing certificate for n2')


def n2_prediction():
    p=dict(q=.5,w=.8,D=1.,Delta=.5,g=.1,td=.01,
           phiA=np.pi/4,phiB=0.,psiA=np.pi,psiB=np.pi/2)
    chi=2.5e-9
    k4,detail=reduced_k4(2,p,chi,[(0,1),(1,2),(2,0)])
    ck4=center(k4)
    archive=HERE.parent/'channels/connected_fourth_matrices.npz'
    with np.load(archive) as reference:
        cross_error=float(la.norm(ck4-reference['ring_K4_centered'],2))
        connected_error=float(la.norm(center(sum(detail['connected'],np.zeros_like(k4)))-reference['ring_connected_centered'],2))
    assert cross_error<1e-15 and connected_error<1e-15
    return dict(parameters=p,chi=chi,n=2,cells=3,
             scope='complete exact-in-g port-fourth-order M3 matrix from independently derived pair reduction; not exact finite-lambda microscopic spectrum',
             pair_literal_states=detail['pair']['literal_states'],logical_dimension=64,
             r_endpoint_ratio=detail['clock']['endpoint_ratio'],r_from_negative_clock_inverse_trace=detail['clock']['r'],
             endpoint_cofactor_identity_error=detail['clock']['cofactor_error'],
             raw_K4_vacuum_scalar=record(k4[0,0]),raw_K4_norm=float(la.norm(k4,2)),
             centered_K4_norm=float(la.norm(ck4,2)),
             sum_connected_centered_norm=float(la.norm(center(sum(detail['connected'],np.zeros_like(k4))),2)),
             independent_channels_matrix_error=cross_error,
             independent_channels_connected_matrix_error=connected_error,
             channels_archive_sha256=sha256(archive.read_bytes()).hexdigest(),
             centered_full_Fock_K4=record(ck4),
             lambda_predictions=[dict(lam=lam,leading_full_Fock_error=float(lam**4*la.norm(ck4,2)))
                                 for lam in (.1,.05)])


def polished_literal_comparison(prediction):
    """Independently process the already fetched, orthonormalized IAS data."""
    directory=HERE.parent/'matching/threecell_inputs/polished_job17797422'
    paths={name:directory/name for name in ('ring_three_cell.json','effective_chain.json','resolvable_80.json','accounting.psv')}
    raw=json.loads(paths['ring_three_cell.json'].read_text())
    effective=json.loads(paths['effective_chain.json'].read_text())
    pair=json.loads(paths['resolvable_80.json'].read_text())
    mat=lambda x:np.array(x['real'],float)+1j*np.array(x['imaginary'],float)
    assert raw['n']==2 and raw['cells']==3 and raw['physical_d']==9
    assert raw['chi']==prediction['chi'] and raw['field_rule']=='hL=lambda^2*chi'
    for key,value in prediction['parameters'].items():assert raw['parameters'][key]==value
    accounting=paths['accounting.psv'].read_text().splitlines()
    account=dict(zip(accounting[0].split('|'),accounting[1].split('|')))
    assert account['State']=='COMPLETED' and account['ExitCode']=='0:0'
    assert int(account['JobIDRaw'])==17797422
    k2=mat(next(r for r in effective['rows'] if r['cells']==3)['matrix_K2_centered'])
    k4=mat(prediction['centered_full_Fock_K4'])
    speed=float(pair['quadratic_symbol']['min_abs_slope_per_lambda_squared'])
    rows=[];scaled=[]
    for entry in sorted(raw['rows'],key=lambda x:x['lam'],reverse=True):
        lam=entry['lam'];assert lam in (.1,.05)
        for block in entry['charge_blocks']:
            assert block['polished_all_orthonormality_error']<1e-11
            assert block['polishing']=='QR of all requested count+1 vectors, Hermitian Rayleigh-Ritz, then trim'
        physical=center(mat(entry['exact_polar_frame']))
        delta2=physical-lam**2*k2
        delta4=delta2-lam**4*k4
        error2=float(la.norm(delta2,2));error4=float(la.norm(delta4,2))
        scaled.append(delta2/lam**4)
        floor=100*entry['max_eigenpair_residual']
        rows.append(dict(lam=lam,centered_K2_error=error2,centered_K2_K4_error=error4,
            K2_K4_error_over_lambda6=error4/lam**6,empirical_100_residual_floor=floor,
            post_K4_error_below_empirical_floor=error4<floor,
            K2_error_over_slow_speed=error2/(lam**2*speed),
            K2_K4_error_over_slow_speed=error4/(lam**2*speed),
            measured_64_state_auxiliary_gap=entry['min_auxiliary_gap'],
            worst_polished_low_basis_gram_error=max(b['orthonormality_error'] for b in entry['charge_blocks'])))
    estimator=(4*scaled[1]-scaled[0])/3
    return dict(job_id=17797422,accounting=account,rows=rows,
       Richardson_K4_matrix_difference=float(la.norm(estimator-k4,2)),
       observed_K2_error_power=float(np.log(rows[0]['centered_K2_error']/rows[1]['centered_K2_error'])/np.log(2)),
       observed_post_K4_error_power_not_resolved=float(np.log(rows[0]['centered_K2_K4_error']/rows[1]['centered_K2_K4_error'])/np.log(2)),
       qualification='Complete matrix comparisons pass; residual floors are empirical, and no sixth-order convergence certificate follows.',
       input_sha256={str(path.relative_to(CONTRIB.parent)):sha256(path.read_bytes()).hexdigest() for path in paths.values()})


def finite_m3_gap_audit():
    """Independent integer Bareiss/Sylvester check of the manager's LDL."""
    source=HERE.parent/'finite_cluster_gap.json'
    certificate=json.loads(source.read_text())
    real=[[0]*6 for _ in range(6)];imag=[[0]*6 for _ in range(6)]
    for i in range(6):real[i][i]=134 if i<3 else 234
    for i,j,value in [(0,1,-80),(1,2,-80),(3,4,-100),(4,5,-100),(0,3,-100)]:
        real[i][j]=real[j][i]=value
    imag[5][2]=-1;imag[2][5]=1
    matrix=[real[i]+[-x for x in imag[i]] for i in range(6)]
    matrix+=[imag[i]+real[i] for i in range(6)]
    def determinant(a):
        a=[row.copy() for row in a];previous=1
        for k in range(len(a)-1):
            pivot=a[k][k];assert pivot!=0
            for i in range(k+1,len(a)):
                for j in range(k+1,len(a)):
                    numerator=pivot*a[i][j]-a[i][k]*a[k][j]
                    assert numerator%previous==0
                    a[i][j]=numerator//previous
            for i in range(k+1,len(a)):a[i][k]=0
            previous=pivot
        return a[-1][-1]
    minors=[determinant([row[:k] for row in matrix[:k]]) for k in range(1,13)]
    assert min(minors)>0
    accumulated=Fraction(1)
    for k,(pivot,minor) in enumerate(zip(certificate['exact_positive_LDL_pivots'],minors),1):
        accumulated*=Fraction(pivot)
        assert accumulated*100**k==minor
    trial=[Fraction(1),Fraction(1,2),Fraction(1,5)]
    numerator=-trial[0]**2-sum(trial[j]*trial[j+1] for j in range(2))
    energy=numerator/sum(x*x for x in trial)
    assert energy==Fraction(-160,129)
    assert Fraction(1,2)-energy>Fraction(87,50)
    clock_gap=-Fraction(1,2)-energy
    charged_gap=Fraction(2,5)-Fraction(1,10)
    even_gap=min(clock_gap,2*charged_gap)
    assert even_gap==Fraction(3,5)
    return dict(status='exact independently checked positivity via Sylvester minors, not numerical eigenvalues',
        integer_matrix_scale=100,positive_leading_principal_minors=minors,
        manager_LDL_products_equal_independent_minors=True,
        clock_trial_energy=str(energy),clock_gap_lower=str(clock_gap),
        finite_g_charged_gap_lower=str(charged_gap),even_M3_gap_lower=str(even_gap),
        source_sha256=sha256(source.read_bytes()).hexdigest(),
        scope='finite64-state code band in exact even M3 sector only; no thermodynamic or global-sector certificate')


def main():
    start=monotonic()
    out=dict(status='independent finite-matrix checks; no thermodynamic IR assertion',
             return_words=return_words(),n1_literal_controls=full_n1_checks(),
             n1_sixth_wrapping=n1_sixth_wrapping(),n2_complete_K4=n2_prediction())
    out['polished_literal_comparison']=polished_literal_comparison(out['n2_complete_K4'])
    out['finite_M3_gap_audit']=finite_m3_gap_audit()
    out['runtime_seconds']=monotonic()-start
    out['source_sha256']=sha256(Path(__file__).read_bytes()).hexdigest()
    (HERE/'m3_audit_checks.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(dict(status='passed',runtime_seconds=out['runtime_seconds'],
                         n1_controls=out['n1_literal_controls'],
                         n2_centered_K4_norm=out['n2_complete_K4']['centered_K4_norm'],
                         n2_endpoint_ratio=out['n2_complete_K4']['r_endpoint_ratio']),indent=2))


if __name__=='__main__':main()
