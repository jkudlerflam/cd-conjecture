"""Standard-library exact Laurent and analytic-branch controls for Team B.
No many-body diagonalization and no imported campaign code.
"""
from fractions import Fraction as F
from pathlib import Path
import cmath
import hashlib
import json
import math
import time


def add(a, b):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, F(0)) + v
    return {k:v for k,v in out.items() if v}


def mul(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            out[i+j] = out.get(i+j,F(0)) + x*y
    return {k:v for k,v in out.items() if v}


def scale(a, t):
    return {k:t*v for k,v in a.items() if t*v}


def power(a, n):
    out={0:F(1)}
    for _ in range(n): out=mul(out,a)
    return out


def evaluate(a, k):
    return sum(complex(v)*cmath.exp(1j*j*k) for j,v in a.items())


def encode(a):
    return {str(k):str(v) for k,v in sorted(a.items())}


def det2(a):
    return a[0][0]*a[1][1]-a[0][1]*a[1][0]


def eig2(a):
    assert abs(complex(a[0][0]).imag)<1e-12 and abs(complex(a[1][1]).imag)<1e-12
    assert abs(a[0][1]-complex(a[1][0]).conjugate())<1e-12
    center=(complex(a[0][0]).real+complex(a[1][1]).real)/2
    radius=math.sqrt(((complex(a[0][0]).real-complex(a[1][1]).real)/2)**2+abs(a[0][1])**2)
    return center-radius,center+radius


def bdg_checks():
    ising=lambda k:[[1-math.cos(k),-1j*math.sin(k)],[1j*math.sin(k),-1+math.cos(k)]]
    tilt=lambda k:[[2*math.sin(k)+math.cos(k),-1j*math.sin(k)],[1j*math.sin(k),2*math.sin(k)-math.cos(k)]]
    di={-1:F(1),0:F(-2),1:F(1)}
    dt={-2:F(-1),0:F(1),2:F(-1)}
    de=pe=0.
    for symbol,polynomial in [(ising,di),(tilt,dt)]:
        for j in range(31):
            k=-math.pi+2*math.pi*j/30
            a,b=symbol(k),symbol(-k)
            de=max(de,abs(det2(a)-evaluate(polynomial,k)))
            for r in range(2):
                for s in range(2):pe=max(pe,abs(a[r][s]+b[1-s][1-r]))
    assert de<1e-12 and pe<1e-12
    roots=[math.pi/6,5*math.pi/6,7*math.pi/6,11*math.pi/6]
    slopes=[2*math.cos(k) for k in roots]
    assert sum(v>0 for v in slopes)==sum(v<0 for v in slopes)==2
    assert max(min(abs(v) for v in eig2(tilt(k))) for k in roots)<1e-12
    assert ising(0)==[[0,0j],[0j,0]]
    assert {j+1:v for j,v in di.items()}=={0:F(1),1:F(-2),2:F(1)}
    return dict(maximum_determinant_error=de,maximum_particle_hole_error=pe,
                ising=dict(determinant_laurent=encode(di),root=0,root_multiplicity=2,
                           kernel_dimension=2,slopes=[-1,1],central_charge=.5),
                tilted_paired=dict(determinant_laurent=encode(dt),roots=roots,
                                   kernel_dimensions=[1]*4,signed_slopes=slopes,central_charge=1))


def sharpness_checks():
    out=[]
    for q,R in [(1,1),(1,4),(2,1),(2,3),(3,2)]:
        p=scale(power({-R:F(1,2),R:F(1,2)},2*q),F((-1)**q))
        assert min(p)==-2*q*R and max(p)==2*q*R
        roots=[(j+.5)*math.pi/R for j in range(2*R)]
        err=max(abs(math.cos(R*k)) for k in roots)
        assert err<1e-12
        N=len(roots)*2*q
        assert N/4==q*R
        out.append(dict(q=q,range=R,roots=roots,kernel_dimension_each=2*q,
                        determinant_laurent=encode(p),total_zero_multiplicity=N,
                        central_charge=q*R,maximum_zero_error=err,bound_saturated=True))
    return out


def reflection_check():
    f=F(4,5)
    diagonal={-1:F(1),0:f,1:F(1)}
    p=add(mul(diagonal,diagonal),scale(mul({-1:F(2),1:F(1)},{-1:F(1),1:F(2)}),F(-1)))
    assert p=={-2:F(-1),-1:2*f,0:f*f-3,1:2*f,2:F(-1)}
    assert det2([[F(2),F(1)],[F(1),F(1)]])==1
    ff=float(f)
    xs=[(ff-math.sqrt(2*ff*ff-1))/2,(ff+math.sqrt(2*ff*ff-1))/2]
    roots=sorted(sign*math.acos(x) for x in xs for sign in (-1,1))
    def symbol(k):
        z=cmath.exp(1j*k)
        return [[ff+z+1/z,z+2/z],[2*z+1/z,ff+z+1/z]]
    energy=lambda k:eig2(symbol(k))[0]
    slopes=[]
    residual=fd_error=0.
    for k in roots:
        x=math.cos(k)
        velocity=-(4*ff-8*x)*math.sin(k)/(2*ff+4*x)
        step=1e-6
        fd=(energy(k+step)-energy(k-step))/(2*step)
        residual=max(residual,abs(energy(k)))
        fd_error=max(fd_error,abs(velocity-fd))
        slopes.append(velocity)
    assert residual<1e-12 and fd_error<1e-8
    assert sum(v>0 for v in slopes)==sum(v<0 for v in slopes)==2
    de=max(abs(det2(symbol(-math.pi+2*math.pi*j/30))-evaluate(p,-math.pi+2*math.pi*j/30)) for j in range(31))
    assert de<1e-12
    x=1/math.sqrt(8)
    gap=math.sqrt(1+8*x*x)-2*x
    assert abs(gap-1/math.sqrt(2))<1e-12
    return dict(S=[[2,1],[1,1]],T=[[1,1],[2,1]],f=str(f),
                reflection_parity_offdiagonal='1/2',determinant_laurent=encode(p),
                determinant_error=de,cosine_roots=xs,roots=roots,signed_slopes=slopes,
                minimum_absolute_speed=min(abs(v) for v in slopes),central_charge=2,
                maximum_root_residual=residual,finite_difference_velocity_error=fd_error,
                zero_field_gap=gap,commuting_control=dict(S=[[2,1],[1,2]],T_eigenvalues=[3,-1],
                                                         zero_field_kernel_dimensions=[2,2],central_charge=2))


def main():
    start=time.monotonic()
    out=dict(scope='Exact microscopic-quadratic controls and abstract logical reflection symbols; no microscopic d7 CFT inference.',
             bdg=bdg_checks(),sharpness=sharpness_checks(),reflection=reflection_check(),all_checks_passed=True)
    out['elapsed_seconds']=time.monotonic()-start
    out['source_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    Path(__file__).with_name('checks.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({key:out[key] for key in ('all_checks_passed','elapsed_seconds','source_sha256')},indent=2))


if __name__=='__main__':main()
