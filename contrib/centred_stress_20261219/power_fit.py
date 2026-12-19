"""Exact relative-error threshold for two currents from powers 2,3,4."""
from power_test import HERE, SIG, read
import numpy as np
from scipy.linalg import eigh, eigvalsh


def geometric(A,B):
    s,Q=eigh(B,A)
    assert min(s)>0
    return (A@Q*np.sqrt(s))@(A@Q).T


def budget(X,Y,Z):
    W=geometric(X,Z)
    b,B=eigvalsh(Y,W)
    assert 0<b and B<1+1.e-7
    delta=max(0.,(1-b)/(1+b))
    hats=[(1-delta)*Q for Q in (X,W,Z)]
    for p,q in zip(hats,[X,Y,Z]):
        t=eigvalsh(p,q)
        assert min(t)>1-delta-1.e-7 and max(t)<1+delta+1.e-7
    x,y,z=hats
    np.testing.assert_allclose(y@np.linalg.solve(x,y),z,rtol=1.e-7,atol=1.e-9)
    return delta


def oriented(group,L,n):
    q=2*np.pi*n/L
    return [np.mean([(v[r]*(SIG if m<0 else 1))[1:,1:] for (p,k,m),v
                     in group.items() if abs(m)==n],axis=0)*q**r/(2*np.pi**2*n)
            for r in (2,3,4)]


def spectra(triple):
    X,Y,Z=triple
    return np.array([eigvalsh(X,Y),eigvalsh(Y,Z),np.sqrt(eigvalsh(X,Z))])


def compare(group,L,n):
    triple=oriented(group,L,n)
    rows=[]
    for u in [slice(2),slice(2,4)]:
        block=[t[u,u] for t in triple]
        rows.append((budget(*block),spectra(block)))
    # One necessary speed correction, using both adjacent moment pairs.
    v=np.vstack([x[1][:2] for x in rows])
    r=np.sqrt(np.max(v,axis=0)/np.min(v,axis=0))
    need=max((r-1)/(r+1))
    return [*sum(([t,*s[:2].ravel()] for t,s in rows),[]),need]


def generated():
    rng=np.random.default_rng(5131690)
    for k in range(120):
        n=2+k%6
        F=rng.standard_normal((2,n))
        F[:,:2]+=np.eye(2)
        if np.linalg.cond(F)>40:
            continue
        v=rng.uniform(.4,2.,n)
        mats=[(F*v**(-r))@F.T for r in (2,3,4)]
        delta=budget(*mats)
        if n==2:
            assert delta<1.e-7
            for u in spectra(mats):
                np.testing.assert_allclose(u,np.sort(v),rtol=1.e-7)
        B=np.array([[1.,-.7],[.2,1.6]])
        np.testing.assert_allclose(delta,budget(*(B@M@B.T for M in mats)),atol=1.e-7)
    print("generated moment and basis checks passed")


if __name__=="__main__":
    generated()
    print("L h m | positive delta v23 v34 | negative delta v23 v34 | common speed lower")
    for path in sorted((HERE/"powers").glob("powers_*.csv"),
                       key=lambda x:int(x.stem[7:].replace("_",""))):
        L,h=map(int,path.stem.split("_")[1:])
        group,_=read(path.parent,L,h,check=False)
        for n in (1,2,3):
            print(L,h,n,*("%.7g"%x for x in compare(group,L,n)))
