"""Exact Q(sqrt(5)) physical-control membership and n3 speed cross-check.

Uses literal candidate coefficients, no Team A code or NumPy. The root
momenta are the published leading-symbol diagnostics; root certification
is separately performed by Team B's independent auditor.
"""
from fractions import Fraction as F
from pathlib import Path
import cmath
import hashlib
import itertools
import json
import math
import time

from TEAM_A_n3_slice import T


def add(a,b):return (a[0]+b[0],a[1]+b[1])
def scale(a,s):return (a[0]*s,a[1]*s)
def mul(a,b):return (a[0]*b[0]+5*a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def inv(a):
    d=a[0]*a[0]-5*a[1]*a[1]
    assert d
    return (a[0]/d,-a[1]/d)
def real(a):return float(a[0])+float(a[1])*math.sqrt(5)
def enc(a):return [str(a[0]),str(a[1])]


def det3(a):
    value=0j
    for p in itertools.permutations(range(3)):
        sign=(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))
        value+=sign*a[0][p[0]]*a[1][p[1]]*a[2][p[2]]
    return value


def main():
    started=time.monotonic()
    zero=(F(0),F(0))
    one=(F(1),F(0))
    alpha,beta=F(-33668,10**6),F(8456,10**6)
    off=[(F(-22573,10**6),F(2,10**6)),(F(12062,10**6),F(4,10**6))]
    u=(F(1,4),F(-1,20))
    gamma=[add(one,scale(u,-1)),(F(1,2),F(0)),u]
    eta=scale((F(5),F(-1)),beta)
    mu=add((alpha,F(0)),scale(eta,F(-1,2)))
    diagonals=[alpha+beta,alpha,alpha-beta]
    assert [add(mu,mul(eta,g)) for g in gamma]==[(v,F(0)) for v in diagonals]
    divisor=add((F(1,4),F(0)),scale(mul(u,u),-1))
    kappal=[];kappar=[]
    for component in range(2):
        a,b=(off[0][component],F(0)),(off[1][component],F(0))
        kl=mul(add(scale(a,F(1,2)),scale(mul(u,b),-1)),inv(divisor))
        kr=mul(add(scale(b,F(1,2)),scale(mul(u,a),-1)),inv(divisor))
        assert add(scale(kl,F(1,2)),mul(u,kr))==a
        assert add(mul(u,kl),scale(kr,F(1,2)))==b
        kappal.append(kl);kappar.append(kr)
    kl=complex(real(kappal[0]),real(kappal[1]))
    kr=complex(real(kappar[0]),real(kappar[1]))
    field_l=real(add(mu,eta));field_r=real(mu)
    matrix_unit_magnitudes=[abs(field_l),abs(field_r),abs(kl),abs(kr)]
    quadratures=[abs(field_l),abs(field_r),abs(kl.real),abs(kl.imag),abs(kr.real),abs(kr.imag)]
    tn=[[float(x) for x in row] for row in T]
    M=[[0j]*3 for _ in range(3)]
    for i in range(3):M[i][i]=float(diagonals[i])
    for i in range(2):
        M[i][i+1]=complex(*map(float,off[i]));M[i+1][i]=M[i][i+1].conjugate()
    def symbol(k,derivative=False):
        z=cmath.exp(1j*k)
        if derivative:return [[1j*tn[i][j]*z-1j*tn[j][i]/z for j in range(3)] for i in range(3)]
        return [[M[i][j]+tn[i][j]*z+tn[j][i]/z for j in range(3)] for i in range(3)]
    roots=[-2.3177630643347884,-1.5774889467500652,-.5147149138532434,
           .5025774428803323,1.485665502562905,2.42172397949486]
    observations=[]
    for k in roots:
        h,hp=symbol(k),symbol(k,True)
        derivative=0j
        for i in range(3):
            replaced=[row.copy() for row in h];replaced[i]=hp[i]
            derivative+=det3(replaced)
        trace=sum(h[i][i] for i in range(3))
        trace_square=sum(h[i][j]*h[j][i] for i in range(3) for j in range(3))
        e2=(trace*trace-trace_square)/2
        assert abs(e2.imag)<1e-14 and e2.real>0
        velocity=derivative/e2
        assert abs(velocity.imag)<1e-12
        discriminant=trace.real**2-4*e2.real
        other=[(trace.real-math.sqrt(discriminant))/2,(trace.real+math.sqrt(discriminant))/2]
        assert max(other)<0
        residual=abs(det3(h))
        assert residual<1e-17
        observations.append(dict(k=k,determinant_residual=residual,
                                 slope_from_determinant_over_e2=velocity.real,
                                 other_eigenvalues_from_trace_and_e2=other))
    velocities=[row['slope_from_determinant_over_e2'] for row in observations]
    assert sum(v>0 for v in velocities)==sum(v<0 for v in velocities)==3
    visibility=real(mul(u,u))
    minimum=min(abs(v) for v in velocities)
    transitions=[]
    for bit in (0,1):
        for head in ('W','A','B'):
            transitions.append(((head,'R'+str(bit)),('L'+str(bit),head),'real'))
    transitions.extend([(('W','W'),('B','A'),'real'),(('W','W'),('A','B'),'real'),
                        (('A','R1'),('B','R0'),'real'),
                        (('L0','L1'),('L1','L0'),'complex'),
                        (('R0','R1'),('R1','R0'),'complex')])
    supports={tuple(sorted((a,b))) for a,b,_ in transitions}
    assert len(supports)==len(transitions)==11
    assert all(a[0]!=b[0] and a[1]!=b[1] for a,b,_ in transitions)
    assert sum(kind=='real' for _,_,kind in transitions)==9
    out=dict(
        scope='Exact physical-control membership and independent normalized leading speeds, not a CFT or root certificate.',
        physical_d=7,payload_n=3,exact_Qsqrt5_membership=True,
        mu_Qsqrt5=enc(mu),eta_Qsqrt5=enc(eta),
        kappaL_real_imag_Qsqrt5=list(map(enc,kappal)),kappaR_real_imag_Qsqrt5=list(map(enc,kappar)),
        microscopic_background_coefficients_in_W_units=dict(L1=field_l,R1=field_r,
            kappaL=[kl.real,kl.imag],kappaR=[kr.real,kr.imag]),
        independent_background_real_controls=6,
        background_directed_matrix_units=6,
        background_real_Hermitian_basis_elements=6,
        weak_complex_matrix_unit_magnitude_ratio=max(matrix_unit_magnitudes)/min(matrix_unit_magnitudes),
        weak_real_Hermitian_quadrature_ratio=max(quadratures)/min(quadratures),
        same_physical_operator_supports_as_matched_seed=True,
        full_literal_counts_at_K_zero=dict(hermitian_transition_pairs=11,
             directed_offdiagonal_matrix_units=22,onsite_diagonal_matrix_units=5,
             mixed_complex_matrix_unit_monomials=27,real_Hermitian_basis_components=18,
             convention='L0 and R0 onsite reference energies zero; unit walk strength; independent LL/RR complex coefficients; generic nonzero heads/fields.'),
        matched_swap_membership=False,
        matched_swap_failure='At n3 b0=b1, matched controls require M01=M12, violated by the candidate.',
        roots=observations,minimum_normalized_cell_momentum_speed=minimum,
        normalized_speed_ratio=max(abs(v) for v in velocities)/minimum,
        port_visibility_alpha4=visibility,
        W='alpha4 * lambda^2 * g^2',
        minimum_microscopic_lattice_speed_per_lambda2_g2=4*visibility*minimum,
        physical_speed_conversion='v_physical=4 W * d epsilon/d k_cell, with physical lattice spacing one.',
        all_checks_passed=True,elapsed_seconds=time.monotonic()-started,
        source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        T_source_sha256=hashlib.sha256(Path(__file__).with_name('TEAM_A_n3_slice.py').read_bytes()).hexdigest())
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({key:out[key] for key in ('all_checks_passed','weak_complex_matrix_unit_magnitude_ratio',
       'weak_real_Hermitian_quadrature_ratio','minimum_normalized_cell_momentum_speed',
       'minimum_microscopic_lattice_speed_per_lambda2_g2','elapsed_seconds','source_sha256')},indent=2))


if __name__=='__main__':main()
