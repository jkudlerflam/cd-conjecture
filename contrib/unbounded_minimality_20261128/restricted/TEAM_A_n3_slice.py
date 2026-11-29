"""Exact coefficient reduction for the real matched-control n3 symbol.
Exploratory algebra on a three-orbital leading symbol, not a CFT claim.
"""
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
import hashlib
import json
import math
import time

T=[[F(-29114923,28749600000),F(-9838709,9583200000),F(-5117509,9583200000)],
   [F(-53812309,9583200000),F(-69800369,14374800000),F(-32305769,14374800000)],
   [F(-205185509,9583200000),F(-187880969,14374800000),F(-69800369,14374800000)]]

def padd(a,b):
    c=[F(0)]*max(len(a),len(b))
    for i,v in enumerate(a):c[i]+=v
    for i,v in enumerate(b):c[i]+=v
    return c

def pscale(a,b):return [v*b for v in a]

def pmul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c

def pval(a,x):
    v=0
    for c in reversed(a):v=v*x+c
    return v

def det3(A):
    return A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0])

u=[2*T[j][j] for j in range(3)]
s01,s12,s02=[T[i][j]+T[j][i] for i,j in [(0,1),(1,2),(0,2)]]
a01,a12,a02=[T[i][j]-T[j][i] for i,j in [(0,1),(1,2),(0,2)]]
b01,b12,b02=[4*T[i][j]*T[j][i] for i,j in [(0,1),(1,2),(0,2)]]
K=-a01*a12*s02+a02*(s01*a12+a01*s12)
a3=8*det3(T)
a2mu=u[0]*u[1]+u[0]*u[2]+u[1]*u[2]-b01-b12-b02
a2z=u[1]*(u[2]-u[0])+b01-b12
a2t=-2*(s12*u[0]+s01*u[2])+2*s02*(s01+s12)-2*a02*(a01+a12)
A,B=-a2mu/a2t,-a2z/a2t
C1=-u[0]*a12*a12-u[1]*a02*a02-u[2]*a01*a01+2*K
q=padd([-u[1],u[2]-u[0],sum(u)],pscale(pmul([B,A],[B,A]),2*s02-u[0]-u[2]))
q=padd(q,pscale(pmul([B,A],[s12-s01,s12+s01]),-2))
c=padd([0,-1,0,1],pscale(pmul([0,1],pmul([B,A],[B,A])),-2))
l=[-a12*a12+a01*a01+2*B*a02*(a01+a12),-(a12*a12+a02*a02+a01*a01)+2*A*a02*(a01+a12)]

def coefficient_values(mu,z,t):
    c0=mu**3-mu*z*z-2*mu*t*t-mu*(a12*a12+a02*a02+a01*a01)-z*(a12*a12-a01*a01)+2*t*a02*(a01+a12)
    c1=mu*mu*sum(u)+mu*z*(u[2]-u[0])-u[1]*z*z+(2*s02-u[0]-u[2])*t*t-2*t*((s12+s01)*mu+(s12-s01)*z)+C1
    c2=a2mu*mu+a2z*z+a2t*t
    return [c0,c1,c2,a3]

def real_cubic_roots(coefficients):
    a,b,c,d=[float(v) for v in reversed(coefficients)]
    b/=a;c/=a;d/=a
    p=c-b*b/3;q=2*b*b*b/27-b*c/3+d
    disc=(q/2)**2+(p/3)**3
    if disc>0:
        cb=lambda x:math.copysign(abs(x)**(1/3),x)
        return [cb(-q/2+math.sqrt(disc))+cb(-q/2-math.sqrt(disc))-b/3]
    if p>=0:return [-b/3]
    angle=math.acos(max(-1,min(1,(3*q/(2*p))*math.sqrt(-3/p))))/3
    return sorted(2*math.sqrt(-p/3)*math.cos(angle-2*math.pi*j/3)-b/3 for j in range(3))

def interval_mul(x,y):
    products=[a*b for a in x for b in y]
    return min(products),max(products)

def interval_poly(p,x):
    y=(F(0),F(0))
    for coefficient in reversed(p):
        y=interval_mul(y,x)
        y=(y[0]+coefficient,y[1]+coefficient)
    return y

def cmul(x,y):return (x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0])

def exact_det_complex(mat):
    result=[F(0),F(0)]
    for perm in permutations(range(3)):
        sign=(-1)**sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))
        term=(F(sign),F(0))
        for i in range(3):term=cmul(term,mat[i][perm[i]])
        for i in range(2):result[i]+=term[i]
    assert result[1]==0
    return result[0]

def exact_coefficient_checks():
    count=0
    for mu,z,t in [(F(1,100),F(1,200),F(1,300)),(F(-3,70),F(1,1000),F(-1,60)),(F(0),F(0),F(0))]:
        coefficients=coefficient_values(mu,z,t)
        for angle in [F(-2),F(-1),F(-2,3),F(0),F(1,3),F(1),F(3)]:
            x,y=(1-angle*angle)/(1+angle*angle),2*angle/(1+angle*angle)
            mat=[]
            for i in range(3):
                row=[]
                for j in range(3):
                    onsite=(mu+z*(1-i)) if i==j else (t if abs(i-j)==1 else F(0))
                    row.append((onsite+(T[i][j]+T[j][i])*x,(T[i][j]-T[j][i])*y))
                mat.append(row)
            assert exact_det_complex(mat)==pval(coefficients,x)
            count+=1
    return count

def main():
    started=time.monotonic()
    assert a3>0 and C1>0
    boxes=[(F(-1017,1000),F(-1015,1000)),(F(1,100),F(11,1000)),(F(1211,1000),F(1213,1000))]
    records=[]
    for box in boxes:
        qrange=interval_poly(q,box)
        assert qrange[0]>0
        signs=[]
        for parameter in [F(0),F(1)]:
            eq=padd(pscale(c,-parameter*a3-C1),pmul(l,q))
            assert eq[3]>0
            values=[pval(eq,endpoint) for endpoint in box]
            assert values[0]*values[1]<0
            signs.append([1 if value>0 else -1 for value in values])
        assert signs[0]==signs[1]
        records.append(dict(r_box=list(map(str,box)),Q_interval=list(map(str,qrange)),
                            endpoint_signs_parameter_zero_and_one=signs))
    # Affine dependence on s=rho^2 makes endpoint signs and nonzero leading
    # coefficient uniform for s in [0,1]. Three boxes exhaust cubic degree.
    mu2=-l[1]/c[3]
    forced_rho2=-(q[2]*mu2+C1)/a3
    assert mu2>0 and forced_rho2>1
    out=dict(scope='No centered symmetric cosine triple {-rho,0,rho}, 0<=rho<=1, in the real matched-swap n3 family. Not a general matched-swap no-go.',
             coefficient_formula_exact_checks=exact_coefficient_checks(),
             detT=str(det3(T)),a3=str(a3),C1=str(C1),A=str(A),B=str(B),
             Q_ascending=list(map(str,q)),C_ascending=list(map(str,c)),L_ascending=list(map(str,l)),
             uniform_parameter_interval=['0','1'],root_boxes=records,
             z_zero_forced_mu_squared=str(mu2),z_zero_forced_rho_squared=str(forced_rho2),
             z_zero_forced_rho_squared_decimal=float(forced_rho2),
             contradiction='For z nonzero each real candidate has Q>0 but z^2=(-rho^2*a3-C1)/Q<0. At z=0 the nonzero solution forces rho^2>1; the origin has a1=C1>0.',
             all_exact_checks_passed=True,elapsed_seconds=time.monotonic()-started,
             source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({key:out[key] for key in ('all_exact_checks_passed','elapsed_seconds','source_sha256')},indent=2))

if __name__=='__main__':main()
