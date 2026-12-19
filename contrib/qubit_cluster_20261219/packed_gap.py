"""Fixed-detuning gap check in both physical parity sectors."""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from dressing import matrices


def small(A,count):
    z=np.arange(A.shape[0])
    seed=np.sin(1.23*(1+z))+1j*np.cos(1.13*(1+z))
    return np.sort(eigsh(A,k=count,which="SA",v0=seed,return_eigenvectors=False,tol=1e-12))


def check(L,u,mu):
    d,T,W=matrices(L,u,mu)
    wrong=np.array([(int(i).bit_count()-L//2)%2 for i in range(len(d))])
    R=sp.diags((d>0)/np.maximum(1,d))
    labels=((d==0)&(wrong==0),(d==0)&(wrong==1))
    leading=[]
    for j,q in enumerate(labels):
        K=2*(W[q][:,q]-T[q]@R@T[:,q])
        vals=small(K,3 if not j else 1)
        leading.append(vals)
    e=leading[0][0]
    target=np.array([leading[1][0],leading[0][2]])-e
    a=(mu-4*u+14/3)/2
    assert np.all(target>=[2*a-1e-9,4*a-1e-9])
    print(L,"leading odd relative parity and next even",*np.round(target,8),flush=True)
    errors=[]
    for eps in (.08,.04):
        H=sp.diags(d)+eps*T+eps**2*W
        e=small(H[wrong==0][:,wrong==0],4)
        f=small(H[wrong==1][:,wrong==1],2)
        gaps=2*(np.array([f[0],e[2]])-e[0])/eps**2
        split=2*(e[1]-e[0])/eps**2
        assert e[1]<f[0] and split<.01
        errors.append(abs(gaps-target))
        print(eps,*np.round(gaps,8),"split below 0.01",flush=True)
    ratios=errors[0]/errors[1]
    assert np.all((ratios>3.8)&(ratios<4.2))
    print("error ratios",*np.round(ratios,5),flush=True)


if __name__=="__main__":
    for n in (8,10,12):
        check(n,1.,.5)
