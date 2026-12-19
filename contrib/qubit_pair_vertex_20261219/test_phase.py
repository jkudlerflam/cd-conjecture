"""Synthetic point data from direct Gaussian characteristic functions."""
from itertools import product
from math import prod
import numpy as np
from calibrate import Q,bound,calibration,neutral,halve
from response import response


def gaussian(rho,angle):
    rng=np.random.default_rng(78268)
    amp=np.array([.48,.64,.39,.73])
    x=rng.normal(size=(12,6))*.29
    C=x@x.T
    table=np.zeros((5,)*4)
    for idx in np.ndindex(table.shape):
        vertices=[j for j,a in enumerate(idx) if a in (1,2)]
        currents=[4+2*j+a-3 for j,a in enumerate(idx) if a>=3]
        if len(currents)>2:
            continue
        m=0j
        for s in product((1,-1),repeat=len(vertices)):
            q=np.zeros(12)
            q[vertices]=s
            fac=prod(amp[i]/2*(1 if idx[i]==1 else -1j*u/rho)
                     for i,u in zip(vertices,s))
            fac*=np.exp(-q@C@q/2)*np.cos(angle*sum(s))
            fac*=1 if not currents else prod(1j*C[i]@q for i in currents)+(
                C[tuple(currents)] if len(currents)==2 else 0)
            m+=fac
        assert abs(m.imag)<1.e-12
        table[idx]=m.real
    return table


def test():
    left,right=halve((1,2,5,7,11))
    for h in (0.,.13,.57,1.):
        def cast(p,x):
            a,b,c,d,e=p
            y=1-x
            return a*y**4+4*b*y**3*x+6*c*x*x*y*y+4*d*x**3*y+e*x**4
        for k,row in enumerate([left,right]):
            assert abs(cast(row,h)-16*cast((1,2,5,7,11),(k+h)/2))<1.e-12
    # Two positive quartics with optimum t=2, worst ratio sqrt(4)=2.
    # Multiply t and 4/t numerator and denominator by (1+t)^3.
    p=[0,1,3,3,1]
    q=[1,3,3,1,0]
    a,b,n=bound([(p,q),([4*x for x in q],p)])
    assert 2<=b<=2+Q(1,10**9) and abs(a-2)<Q(1,10**8)
    print("analytic optimum",float(a),float(b),"cells",n)
    for angle in [0.,.61]:
        rho=1.43
        table=gaussian(rho,angle)
        x=Q(float(rho*rho))
        def val(row):
            return sum(c*x**j for j,c in enumerate(row))
        err=max(float(abs(val(p)/val(q)-1)) for p,q in neutral(table))
        assert err<1.e-12
        cur=max(abs(r) for kind,labels,terms,r in response(table,float(x)))
        assert cur<1.e-12
        a,b,n=calibration(table)
        assert b<1+Q(2,10**9) and abs(float(a)-rho*rho)<1.e-6
        print("angle",angle,"neutral %.3g current %.3g t %.9f cells %d"%(err,cur,float(a),n))
        table[(1,)*4]*=1.2
        a,b,n=calibration(table)
        assert b>1.001
        print("altered B^4",float(a),float(b),"cells",n)


if __name__=="__main__":
    test()
