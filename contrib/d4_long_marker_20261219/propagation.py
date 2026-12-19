"""Finite noncommuting path checks and exact scalar increment bounds."""
from fractions import Fraction as F
import numpy as np
from spacing import table


def scalar(w,z,n):
    g,c=[0],[]
    for j in range(n):
        g.append(1/(z-w*w*g[-1]))
        c.append(g[-1] if not c else c[-1]*w*g[-1])
    return g,c


def paths():
    rng=np.random.default_rng(4482709)
    seen=0
    for b in (2,3,5,8):
        for trial in range(8):
            w=rng.uniform(.5,2.)
            r=2*w
            s=r+rng.uniform(.001,.6)
            n=16
            lo,x=scalar(w,s,n)
            hi,y=scalar(w,r,n)
            prev=np.zeros((b,b))
            H=np.kron(np.diag(-w*np.ones(n-1),1)+np.diag(-w*np.ones(n-1),-1),
                      np.eye(b,dtype=complex))
            for j in range(n):
                a=slice(j*b,(j+1)*b)
                Q=np.linalg.qr(rng.normal(size=(b,b))+1j*rng.normal(size=(b,b)))[0]
                H[a,a]=(Q*rng.uniform(r,s,size=b))@Q.conj().T
                Y=np.linalg.inv(H[:a.stop,:a.stop])
                sv=np.linalg.svd(Y[:b,a],compute_uv=False)
                assert sv.min()>x[j]-1.e-11 and sv.max()<y[j]+1.e-11
                cur=Y[:b,:b]
                diff=np.linalg.eigvalsh(cur-prev)
                assert diff.min()>lo[j+1]-lo[j]-1.e-11
                assert diff.max()<hi[j+1]-hi[j]+1.e-11
                prev=cur
                seen+=1
    print(seen,"noncommuting transfer and endpoint increment bounds")


def rational():
    w=F(3,5)
    h,l=F(3,1000),F(4,1000)
    u=F(5,1000)
    z=2*w+2*u
    t=table(z,w,h,l,45)
    lo,x=scalar(w,z+u,46)
    hi,y=scalar(w,z-u,46)
    for j in range(46):
        assert lo[j+1]-lo[j]<=t[j]-t[j-1]<=hi[j+1]-hi[j]
        for g,c in ((lo,x),(hi,y)):
            assert g[j+1]-g[j]==(w*c[j-1])**2*g[j+1] if j else c[0]==g[1]
    print("exact rational increment comparison on 46 Clifford paths")


if __name__=="__main__":
    paths()
    rational()
