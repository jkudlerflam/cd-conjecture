"""Independent tiny-matrix audit of Gaussian/readout matching inputs.

No cluster or many-body production job. Only numpy/scipy are required.
The clock, carrier, covariance and CAR matrices are assembled here rather
than imported from the other workers or the preceding contributions.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path
from time import monotonic

import numpy as np
import scipy.linalg as la
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def record(a):
    a = np.asarray(a)
    return {"real": a.real.tolist(), "imaginary": a.imag.tolist()}


def clock_data(n, q, fields=None):
    fields = np.zeros(n) if fields is None else np.asarray(fields, float)
    potential = np.r_[0., np.cumsum(fields)]
    h = np.diag(potential) - q*(np.eye(n+1, k=1)+np.eye(n+1, k=-1))
    h[0, 0] -= 1.
    e, u = la.eigh(h)
    v = u[:, 0] * np.sign(u[0, 0])
    inverse = (u[:, 1:] / (e[1:]-e[0])) @ u[:, 1:].T
    p = v*v
    cumulative = np.cumsum(p)
    source = np.column_stack([v*(np.arange(n+1)>i) for i in range(n)])
    f = (inverse @ source)/v[:, None]
    current = np.array([[-cumulative[min(i,j)]*np.sum(p[max(i,j)+1:])
                         for j in range(n)] for i in range(n)])
    conductance = q*v[:-1]*v[1:]
    c_spectral = source.T @ inverse @ source
    c_current = (current/conductance) @ current.T
    increments = -current/conductance
    b = np.array([(n-i+q*q/(1-q*q))/(1-q*q) for i in range(n)])
    visibility_log_derivative = -2*(f[0, :]+f[-1, :])
    return dict(energy=e[0], vector=v, ratios=v[1:]/v[:-1],
                visibility=(v[0]*v[-1])**2, covariance=c_spectral,
                current_covariance=c_current, f=f, increments=increments,
                log_derivative=visibility_log_derivative, B=b)


def readout_audit():
    checks = []
    for n, q, fields in [(1, .21, [0.]), (2, .21, [0., 0.]),
                          (2, .21, [.14, .07]), (4, .25, [.03, .2, .1, .04]),
                          (5, .0625, [.05, 0., .08, .01, .13])]:
        d = clock_data(n, q, fields)
        zero = clock_data(n, q)
        assert np.max(d['ratios']) < q
        assert n == 1 or np.max(np.diff(d['ratios'])) <= 1e-14
        assert np.min(d['increments']) > 0
        assert np.all(d['log_derivative'] < 0)
        assert np.all(-d['log_derivative'] <= 2*d['B'])
        error = la.norm(d['covariance']-d['current_covariance'])
        assert error < 1e-13
        h = 1e-5
        derivative_errors = []
        for i in range(n):
            step = np.zeros(n); step[i] = h
            vp = clock_data(n, q, np.asarray(fields)+step)['visibility']
            vm = clock_data(n, q, np.asarray(fields)-step)['visibility']
            derivative_errors.append(abs((np.log(vp)-np.log(vm))/(2*h)-d['log_derivative'][i]))
        assert max(derivative_errors) < 1e-7
        ratio = d['visibility']/zero['visibility']
        lower = np.exp(-2*np.dot(fields, d['B']))
        assert lower-1e-13 <= ratio <= 1+1e-13
        checks.append(dict(n=n, q=q, fields=fields, clock_energy=float(d['energy']),
                           vector=d['vector'].tolist(), covariance=d['covariance'].tolist(),
                           current_formula_error=float(error),
                           endpoint_log_derivative=d['log_derivative'].tolist(),
                           endpoint_log_derivative_upper_bound=(2*d['B']).tolist(),
                           finite_difference_max_error=max(derivative_errors),
                           integrated_visibility_ratio=float(ratio),
                           integrated_visibility_lower_bound=float(lower)))

    # Exact n=1 local cell; h enters as lambda^2 chi in the construction.
    q = .21
    s = np.sqrt(1+4*q*q)
    gamma = (1-1/s)/2
    c = q*q/s**3
    zeta = q*q/(1+4*q*q)
    log_derivative = -2/(1+4*q*q)
    n1 = clock_data(1, q)
    assert abs(n1['covariance'][0,0]-c) < 1e-15
    assert abs(n1['visibility']-zeta) < 1e-15
    assert abs(n1['log_derivative'][0]-log_derivative) < 1e-14
    exact_rows=[]
    for h in (.01, .005):
        exact = (h-1-np.sqrt((1+h)**2+4*q*q))/2
        e0 = (-1-s)/2
        residual=exact-e0-gamma*h+c*h*h
        exact_rows.append(dict(h=h, second_order_residual=float(residual),
                               residual_over_h_cubed=float(residual/h**3)))
    return dict(cases=checks, n1_exact=dict(q=q, gamma=gamma, C=c, zeta=zeta,
                log_visibility_derivative=log_derivative, Taylor_check=exact_rows))


def covariance(v, j):
    e, u = la.eigh(v)
    root = (u*np.sqrt(e))@u.T
    inverse_root = (u/np.sqrt(e))@u.T
    a = root@j@root
    ev, uv = la.eigh(a)
    absolute = (uv*np.abs(ev))@uv.T
    return inverse_root@absolute@inverse_root


def gaussian_audit():
    rng = np.random.default_rng(20261128)
    cases=[]
    eta = .17
    for size, ratio in product((2, 4, 6), (1., 100., 10000.)):
        speeds = np.geomspace(1., ratio, size)
        v0 = np.diag(speeds)
        root = np.diag(np.sqrt(speeds))
        x = rng.normal(size=(size,size)); x=(x+x.T)/2
        x *= eta/la.norm(x,2)
        v = v0+root@x@root
        j = np.diag([1.]*(size//2)+[-1.]*(size//2))
        g = covariance(v,j)
        ge = la.eigvalsh(g)
        lower = np.sqrt((1-eta)/(1+eta)); upper=1/lower
        assert min(ge) >= lower-1e-8 and max(ge) <= upper+1e-8
        riccati = la.norm(g@v@g-j@v@j)/la.norm(v)
        canonical = la.norm(g@j@g-j)
        assert riccati < 1e-9 and canonical < 1e-8
        cases.append(dict(branches=size, velocity_ratio=ratio, relative_interaction_norm=eta,
                           covariance_eigenvalue_min=float(min(ge)),
                           covariance_eigenvalue_max=float(max(ge)),
                           riccati_relative_error=float(riccati),
                           canonical_identity_error=float(canonical)))
    # Saturates both bounds: V0=I and an opposite-chirality coupling eta.
    j=np.diag([1.,-1.]); v=np.array([[1.,eta],[eta,1.]])
    exact=np.array([[1.,-eta],[-eta,1.]])/np.sqrt(1-eta*eta)
    assert la.norm(covariance(v,j)-exact) < 1e-14
    sharpness=la.eigvalsh(exact)
    assert abs(sharpness[0]-np.sqrt((1-eta)/(1+eta))) < 1e-14
    threshold=11/61
    assert abs(3*np.sqrt((1-threshold)/(1+threshold))-2.5) < 1e-14
    return dict(cases=cases, saturated_two_branch_eigenvalues=sharpness.tolist(),
                eta_dimension_5_over_2_threshold=threshold,
                conclusion='finite Gaussian statement only; no exact microscopic RG assertion')


def mixed_source_audit():
    out=[]
    for n in (1,2,3):
        q=.21; d=clock_data(n,q); beta=np.sqrt(2*d['visibility'])
        bits=list(product((0,1),repeat=n))
        multipliers=np.array([np.dot(left,d['f'][-1,:])+np.dot(right,d['f'][0,:])
                              for left,right in product(bits,repeat=2)])
        bsum=sum(d['B'])
        # Literal port target columns have their own bit words and two
        # orthogonal head species. Their singular values are beta*|s_b|.
        source_norm=beta*max(abs(multipliers))
        assert source_norm <= beta*bsum
        gap=3.; delta=.5; zeta=d['visibility']
        old=8*n*zeta/gap**2+8*n*np.sqrt(zeta)/(delta*gap)
        new=8*n*zeta/gap**2+4*zeta*bsum/gap
        out.append(dict(n=n,q=q,zeta=float(zeta),Bsum=float(bsum),
                         exact_VRFP_norm_per_abs_chi=float(source_norm),
                         improved_VRFP_bound_per_abs_chi=float(beta*bsum),
                         old_mixed_bound_per_abs_chi=float(old),
                         new_mixed_bound_per_abs_chi=float(new),
                         old_to_new_bound_ratio=float(old/new)))
    return out


def independent_band(p):
    n=p['n']; m=n+1; size=2*m
    cd=clock_data(n,p['q']); a=p['Delta']-cd['energy']
    h=np.diag([a]*m+[a+p['D']]*m).astype(complex)
    for k in range(n):
        h[k,k+1]=h[k+1,k]=-p['w']
        h[m+k,m+k+1]=h[m+k+1,m+k]=-1.
    h[0,m]=h[m,0]=-1.
    h[-1,n]=-1j*p['td']; h[n,-1]=1j*p['td']
    inverse=la.inv(np.kron(h,np.eye(size))+np.kron(np.eye(size),h))
    source=np.zeros(size*size); source[(size-1)*size]=1.
    propagated=inverse@source
    left=np.column_stack([propagated*np.repeat(np.arange(size)==i,size) for i in range(n)])
    right=np.column_stack([propagated*np.tile(np.arange(size)==i,size) for i in range(n)])
    scale=p['D']**(2*n+2)
    t=-2*(left.conj().T@inverse@right).real*scale
    onsite=-2j*(left.conj().T@inverse@left+right.conj().T@inverse@right).imag*scale
    gamma=np.array([sum(cd['vector'][i+1:]**2) for i in range(n)])
    field=np.diag(gamma)*p['epsilon']/p['q']**2
    def symbol(k): return t*np.exp(1j*k)+t.T*np.exp(-1j*k)+onsite+field
    def determinant(k): return float(np.linalg.det(symbol(k)).real)
    grid=np.linspace(-np.pi,np.pi,2049)
    roots=[]
    for lo,hi in zip(grid[:-1],grid[1:]):
        if determinant(lo)*determinant(hi)<0:
            roots.append(brentq(determinant,lo,hi,xtol=1e-14))
    assert len(roots)==2*n
    vectors=[]; speeds=[]; residuals=[]
    for k in roots:
        e,u=la.eigh(symbol(k)); column=u[:,np.argmin(abs(e))]
        column *= np.exp(-1j*np.angle(column[-1]))
        vectors.append(column)
        speeds.append(np.vdot(column,(1j*t*np.exp(1j*k)-1j*t.T*np.exp(-1j*k))@column).real)
        residuals.append(la.norm(symbol(k)@column))
    return np.array(roots),np.column_stack(vectors),np.array(speeds),residuals


def car_annihilator(modes, index):
    a=np.zeros((2**modes,2**modes),complex)
    for state in range(2**modes):
        if state&(1<<index):
            parity=(state&((1<<index)-1)).bit_count()
            a[state^(1<<index),state]=(-1)**parity
    return a


def projected_readout_audit():
    source=HERE.parent/'matching'/'diagnostic.json'
    p=json.loads(source.read_text())
    roots,u,speeds,residuals=independent_band(p)
    reference=np.array([r['k'] for r in p['roots']])
    root_error=max(abs(roots-reference))
    slope_error=max(abs(speeds-np.array([r['slope'] for r in p['roots']])))/min(abs(speeds))
    assert root_error < 1e-9 and slope_error < 1e-8
    c=clock_data(2,p['q'])['covariance'][0,1]
    pairs=list(combinations(range(4),2))
    wedge=np.array([u[0,a]*u[1,b]-u[1,a]*u[0,b] for a,b in pairs])
    vertex=-2*c*np.outer(wedge.conj(),wedge)
    # Fully independent CAR action on the 16-dimensional branch Fock space.
    annihilators=[car_annihilator(4,a) for a in range(4)]
    orbitals=[sum(u[i,a]*annihilators[a] for a in range(4)) for i in range(2)]
    quartic=-2*c*orbitals[0].conj().T@orbitals[1].conj().T@orbitals[1]@orbitals[0]
    two=[(1<<a)+(1<<b) for a,b in pairs]
    tensor_error=la.norm(quartic[np.ix_(two,two)]-vertex)
    assert tensor_error < 1e-18
    # A diagonal orbital rephasing leaves the density tensor unchanged.
    phase=np.exp(1j*np.array([.31,-.72]))
    uphase=phase[:,None]*u
    wphase=np.array([uphase[0,a]*uphase[1,b]-uphase[1,a]*uphase[0,b] for a,b in pairs])
    gauge_error=la.norm(-2*c*np.outer(wphase.conj(),wphase)-vertex)
    assert gauge_error < 1e-18
    a=pairs.index((0,3)); b=pairs.index((1,2))
    mismatch=abs(np.angle(np.exp(1j*(roots[0]+roots[3]-roots[1]-roots[2]))))
    density=np.zeros((4,4))
    for idx,(i,j) in enumerate(pairs):
        density[i,j]=density[j,i]=vertex[idx,idx].real
    # For psi_a=exp(i phi_a), rho_a=J_a partial phi_a/(2pi).
    # Therefore E_ab=J_a J_b Gamma_ab;ab/(2pi), a!=b.
    chirality=np.diag(np.sign(speeds))
    v0root=np.diag(1/np.sqrt(abs(speeds)))
    forward=chirality@density@chirality/(2*np.pi)
    eta_per_h2_over_W=la.norm(v0root@forward@v0root,2)
    return dict(parameters={k:p[k] for k in ['n','q','w','D','td','epsilon']},
                independent_roots=roots.tolist(),independent_signed_speeds=speeds.tolist(),
                max_root_disagreement=float(root_error),relative_slope_disagreement=float(slope_error),
                max_null_residual=float(max(residuals)), C01=float(c),
                physical_null_vectors=record(u),pair_order=[list(x) for x in pairs],
                wedge=record(wedge), readout_quartic_tensor_per_hL_squared=record(vertex),
                direct_CAR_tensor_error=float(tensor_error),orbital_gauge_error=float(gauge_error),
                opposite_pair_transfer=dict(outgoing=[0,3],incoming=[1,2],
                    magnitude_per_hL_squared=float(abs(vertex[a,b])),
                    coefficient_per_hL_squared=record(vertex[a,b]),
                    mismatch=float(mismatch)),
                forward_eta_per_hL_squared_over_W=float(eta_per_h2_over_W),
                forward_matrix_per_hL_squared=record(forward),
                matching_source_sha256=sha256(source.read_bytes()).hexdigest(),
                status='independent numerical finite-matrix check, not interval or CFT certificate')


def hf_audit():
    """Check Wick signs by exact 16-state Gaussian density-matrix traces."""
    source=HERE.parent/'matching'/'d_team_point.json'
    p=json.loads(source.read_text())
    unpack=lambda r:np.array(r['real'])+1j*np.array(r['imaginary'])
    u=unpack(p['K2_quartic_pair_tensor'])
    density=unpack(p['first_order_HF_from_full_quartic']['density_matrix'])
    reported=unpack(p['first_order_HF_from_full_quartic']['HF_bond_quadratic'])
    pairs=list(combinations(range(4),2))
    aa=[car_annihilator(4,j) for j in range(4)]
    quartic=np.zeros((16,16),complex)
    for r,(i,j) in enumerate(pairs):
        for s,(k,l) in enumerate(pairs):
            quartic+=u[r,s]*aa[i].conj().T@aa[j].conj().T@aa[l]@aa[k]
    # density_ij=<c_i^dagger c_j> is the transpose of the one-body
    # occupation matrix f(h); this convention is checked explicitly below.
    occupations,basis=la.eigh(density.T)
    assert min(occupations)>0 and max(occupations)<1
    kernel=(basis*np.log((1-occupations)/occupations))@basis.conj().T
    generator=sum(kernel[i,j]*aa[i].conj().T@aa[j] for i in range(4) for j in range(4))
    state=la.expm(-generator); state/=np.trace(state)
    direct_density=np.array([[np.trace(state@aa[i].conj().T@aa[j]) for j in range(4)]
                              for i in range(4)])
    density_error=la.norm(direct_density-density,2)
    assert density_error < 1e-13
    sigma=np.empty((4,4),complex)
    for i in range(4):
        commutator=aa[i]@quartic-quartic@aa[i]
        for j in range(4):
            sigma[i,j]=np.trace(state@(commutator@aa[j].conj().T+aa[j].conj().T@commutator))
    error=la.norm(sigma-reported,2)
    assert error < 1e-20
    wick=sum(u[r,s]*(density[i,k]*density[j,l]-density[i,l]*density[j,k])
             for r,(i,j) in enumerate(pairs) for s,(k,l) in enumerate(pairs))
    energy=np.trace(state@quartic)
    assert abs(energy-wick)<1e-20
    clock=clock_data(2,p['parameters']['q'])
    gamma=np.array([sum(clock['vector'][i+1:]**2) for i in range(2)])
    field_expected=np.diag(gamma)*p['chi']
    field_saved=unpack(p['one_cell_F'])
    bond=unpack(p['K2_quadratic_bond'])
    onsite=bond[:2,:2]+bond[2:,2:]
    assert la.norm(field_saved-field_expected)<1e-23
    assert la.norm(unpack(p['finite_g_M'])-onsite)<1e-23
    fermi=p['finite_g_vacuum_extracted_quadratic']
    momenta=np.array([r['k'] for r in fermi['roots']])
    slopes=np.array([r['slope'] for r in fermi['roots']])
    orbitals=np.column_stack([np.r_[unpack(r['eigenvector']),
                         np.exp(1j*r['k'])*unpack(r['eigenvector'])] for r in fermi['roots']])
    wedges=np.array([[orbitals[i,a]*orbitals[j,b]-orbitals[j,a]*orbitals[i,b]
                      for a,b in pairs] for i,j in pairs])
    gamma=wedges.conj().T@u@wedges
    eforward=np.zeros((4,4))
    for r,(a,b) in enumerate(pairs):
        eforward[a,b]=eforward[b,a]=np.sign(slopes[a]*slopes[b])*gamma[r,r].real/(2*np.pi)
    relative_eta=la.norm(eforward/np.sqrt(abs(slopes[:,None]*slopes[None,:])),2)
    assert abs(relative_eta-p['chiral_projection']['relative_forward_operator_norm'])<1e-14
    active=[]
    for first,second in combinations(pairs,2):
        if set(first).isdisjoint(second):
            mismatch=abs(np.angle(np.exp(1j*(sum(momenta[list(first)])-sum(momenta[list(second)])))))
            active.append(dict(outgoing=list(first),incoming=list(second),mismatch=float(mismatch)))
    fullpairs=list(combinations_with_replacement(range(4),2))
    strict=[]
    for first,second in combinations(fullpairs,2):
        mismatch=abs(np.angle(np.exp(1j*(sum(momenta[list(first)])-sum(momenta[list(second)])))))
        strict.append((float(mismatch),list(first),list(second)))
    closest=min(strict)
    return dict(scope='finite-g K2 diagnostic outside selector hypotheses; no many-body IR conclusion',
                parameters=p['parameters'],chi=p['chi'],
                gaussian_state_density_reconstruction_error=float(density_error),
                exact_Fock_double_commutator_HF_error=float(error),
                exact_Fock_Wick_energy_error=float(abs(energy-wick)),
                field_exactly_once_error=float(la.norm(field_saved-field_expected)),
                bond_to_onsite_error=float(la.norm(unpack(p['finite_g_M'])-onsite)),
                independently_projected_forward_eta=float(relative_eta),
                derivative_free_distinct_branch_quartets=sorted(active,key=lambda x:x['mismatch']),
                strict_pair_margin_including_repetitions=dict(mismatch=closest[0],
                          outgoing=closest[1],incoming=closest[2]),
                direct_HF_bond=record(sigma),
                source_sha256=sha256(source.read_bytes()).hexdigest(),
                warning='A large sufficient root-displacement bound does not itself prove a pair resonance or loss of four roots.')


def main():
    start=monotonic()
    out=dict(agent='Team C independent auditor, /root/auditor',
             requested_model='gpt-6-astra',requested_reasoning='max',workers=1,
             scope='tiny independent clock, carrier, covariance and CAR algebra checks')
    out['readout']=readout_audit()
    out['gaussian']=gaussian_audit()
    out['mixed_source']=mixed_source_audit()
    out['projected_readout']=projected_readout_audit()
    out['finite_g_HF']=hf_audit()
    out['runtime_seconds']=monotonic()-start
    out['script_sha256']=sha256(Path(__file__).read_bytes()).hexdigest()
    (HERE/'audit_checks.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(dict(status='passed',runtime_seconds=out['runtime_seconds'],
                          readout_transfer=out['projected_readout']['opposite_pair_transfer'],
                          forward_eta_per_hL_squared_over_W=out['projected_readout']['forward_eta_per_hL_squared_over_W']),indent=2))


if __name__=='__main__':
    main()
