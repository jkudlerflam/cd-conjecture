"""Compare the periodic inverse current Grams with the open direct moments."""
from pathlib import Path
import sys
import numpy as np
from numpy.polynomial import Polynomial
from scipy.linalg import eigvalsh, eigh
from flux_fit import read, SETS, regress
from completion import factors

HERE=Path(__file__).resolve().parent
RINGS=HERE.parent/"centred_stress_20261219"
sys.path.insert(0,str(RINGS))
from currents_summary import load


def direct(data,sub):
    d,b,p,q,r,s,C,H,J=data
    edge,mid=sub
    i=edge,edge
    j=mid,edge,edge
    for u in (slice(2),slice(2,4)):
        A=regress(d[i],b[i],-C[i+(u,u)])[0][0]
        U=regress(p[j],q[j],H[j+(u,u)])[0][0]
        assert min(eigvalsh(A))>0 and min(eigvalsh(U))>0
        yield A,U


def rings():
    paths=(RINGS/"currents").glob("currents_*_1783.csv")
    for path in sorted(paths,key=lambda p:int(p.stem.split("_")[1])):
        rows={i:[] for i in (1,2,3)}
        for L,h,n,G in load(path):
            assert h==1.783
            Q=G[1:,1:].real*(2*abs(n)/L**2)
            if n<0:
                sig=np.array([1,1,-1,-1])
                Q*=np.outer(sig,sig)
            rows[abs(n)].append(Q)
        for m,group in rows.items():
            Q=np.mean(group,axis=0)
            assert eigvalsh(Q)[0]>0
            yield L,m,Q


def ray(A,U,C):
    # Maximize A(x)^3 / (U(x)^2 C(x)) on the real projective line.
    a,u,c=[Polynomial([z[0,0],2*z[0,1],z[1,1]]) for z in (A,U,C)]
    f=3*a.deriv()*u*c-2*a*u.deriv()*c-a*u*c.deriv()
    candidates=[[0.,1.],[1.,0.]]
    for t in Polynomial(f.coef[:5]).roots():
        if abs(t.imag)<1.e-7:
            candidates.append([1.,t.real])
    x=np.array(candidates)
    sig=lambda Z:((x@Z)*x).sum(axis=1)
    return (sig(A)**3/(sig(U)**2*sig(C))).max()**.5


def measure(A,U,C):
    D,R,S,K=factors(A,U,C)
    lo,eta=eigvalsh(D,S)
    w=ray(A,U,C)
    assert 0<w<=eta*(1+1.e-7)
    z=w**(2/3)
    t,H=eigh(C,U)
    weighted=(U@H*np.cbrt(t))@(U@H).T
    b,q=eigvalsh(A,weighted)
    assert z<=q*(1+1.e-7) and q<=eta**(2/3)*(1+1.e-7)
    budget=lambda t:max(0.,(t-1)/(t+1))
    return lo,eta,w,budget(z),b,q,budget(q),budget(q if b>=1 else eta**(2/3))


def test():
    rng=np.random.default_rng(707224)
    for i in range(70):
        n=2+i%6
        F=np.column_stack((np.eye(2),rng.normal(size=(2,n-2))))
        v=np.exp(rng.uniform(-1.,1.,size=n))
        A,U,C=[(F*v**p)@F.T for p in (0,1,-2)]
        # Ring oscillator amplitude and gap with the stated units.
        L,m=36,1+i%3
        W=(2*np.pi*np.sqrt(m)*F/np.sqrt(2))/(2*np.pi*m*v/L)
        np.testing.assert_allclose(2*m*W@W.T/L**2,C)
        lo,eta,w,eps,b,q,err,upper=measure(A,U,C)
        assert eta<1+1.e-9 and q<1+1.e-9
        if n==2:
            np.testing.assert_allclose([lo,eta,w],1)
        C*=rng.uniform(.03,2.)
        val=measure(A,U,C)
        t=np.arange(4000)*np.pi/4000
        Z=np.array([np.cos(t),np.sin(t)])
        a,u,c=[(Z*(M@Z)).sum(axis=0) for M in (A,U,C)]
        assert val[2]**2>=(a**3/(u**2*c)).max()*(1-1.e-9)
        B=rng.normal(size=(2,2))
        if np.linalg.cond(B)<15:
            np.testing.assert_allclose(val,measure(*(B.T@M@B for M in (A,U,C))),
                                       rtol=2.e-8,atol=1.e-10)
    print("70 oscillator, moment, directional and basis checks passed")


if __name__=="__main__":
    test()
    data=list(rings())
    for name in sys.argv[1:]:
        obs=read(Path(name))
        print(name)
        print("set L m | plus lo eta ray eps b q lower upper | minus lo eta ray eps b q lower upper")
        for label,sel in SETS.items():
            ab=list(direct(obs,sel))
            for L,m,Q in data:
                scores=[measure(A,U,C) for (A,U),C in zip(ab,(Q[:2,:2],Q[2:,2:]))]
                print(label,L,m,*[" ".join("%.7g"%v for v in a) for a in scores],sep=" ")
