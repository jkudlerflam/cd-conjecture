# Independent check of hierarchy/factorized.py's Ogata-Shiba J->0+ identity on an OPEN chain:
# exact ED of SU(n) t-J (d=4 states 0..n) at small J vs S(l) = S_FF(l) + sum_m p_m(l) S_spin(m),
# with the squeezed chain weights w_i (prob. particles i,i+1 adjacent) either uniform (their choice) or exact.
import numpy as np, itertools, sys
from advtools import *
n=int(sys.argv[1]); L=int(sys.argv[2]); N=int(sys.argv[3]); J=float(sys.argv[4])
def bond(J,t=1.):
    h=np.zeros((16,16)); ix=lambda a,b:4*a+b
    for a in range(1,n+1):
        h[ix(0,a),ix(a,0)]=h[ix(a,0),ix(0,a)]=-t
        for b in range(1,n+1):
            if a!=b: h[ix(b,a),ix(a,b)]+=J; h[ix(a,b),ix(a,b)]-=J
    return h
q=[np.array([1 if s==a else 0 for s in range(4)]) for a in range(1,4)]
cnt=[N//n+(1 if a<N%n else 0) for a in range(n)]+[0]*(3-n)
B=multiset_basis(4,L,[L-N]+cnt)
w,v=lowest(chain_H(bond(J),4,L,False,B),2)
Sex=ent_profile(v[:,0],4,L,B)
# free fermions
Hf=-np.eye(L,k=1)-np.eye(L,k=-1); e,U=np.linalg.eigh(Hf); Phi=U[:,:N]
confs=list(itertools.combinations(range(L),N))
amp=np.array([np.linalg.det(Phi[list(c),:]) for c in confs]); pr=amp**2; pr/=pr.sum()
wi=np.zeros(N-1)
for c,p in zip(confs,pr):
    for i in range(N-1):
        if c[i+1]==c[i]+1: wi[i]+=p
C=Phi@Phi.T
def spinS(weights):
    # squeezed SU(n) chain sum w_i (P-1), N sites, d=n, content cnt
    P=np.zeros((n*n,n*n))
    for a in range(n):
        for b in range(n): P[b*n+a,a*n+b]=1
    # embed into d=4 generic tool: use d=n directly
    import advtools as A
    qs=[np.array([1 if s==a else 0 for s in range(n)]) for a in range(n)]
    Bs=A.sector_basis(n,N,qs,tuple(cnt[:n]))
    H=None
    for i,wt in enumerate(weights):
        hb=np.zeros((n*n,n*n)); hb+=wt*(P-np.eye(n*n))
        # bond-specific: build H with single bond by placing weights via separate chain_H calls
        Hi=bond_only(hb,n,N,i,Bs)
        H=Hi if H is None else H+Hi
    ww,vv=A.lowest(H,1)
    return np.concatenate([[0],A.ent_profile(vv[:,0],n,N,Bs),[0]])
def bond_only(hb,d,N,i,Bs):
    import scipy.sparse as sp
    conf=digits(np.sort(Bs),d,N); pw=d**np.arange(N-1,-1,-1); Bs=np.sort(Bs)
    rows=[];cols=[];vals=[]
    cin=conf[:,i]*d+conf[:,i+1]
    for c in range(d*d):
        idx=np.nonzero(cin==c)[0]
        for r in np.nonzero(np.abs(hb[:,c])>1e-14)[0]:
            a,b=divmod(r,d); new=Bs[idx]+(a-conf[idx,i])*pw[i]+(b-conf[idx,i+1])*pw[i+1]
            rows.append(np.searchsorted(Bs,new)); cols.append(idx); vals.append(np.full(len(idx),hb[r,c]))
    return sp.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(len(Bs),len(Bs)))
def fact(Ss):
    out=[]
    for l in range(1,L):
        nu=np.clip(np.linalg.eigvalsh(C[:l,:l]),0,1); ee=nu[(nu>1e-13)&(nu<1-1e-13)]
        Sff=-(ee*np.log(ee)+(1-ee)*np.log(1-ee)).sum()
        p=np.array([1.])
        for x in nu: p=np.convolve(p,[1-x,x])
        k=min(len(p),N+1); out.append(Sff+(p[:k]*Ss[:k]).sum())
    return np.array(out)
Su=fact(spinS(np.ones(N-1))); Sw=fact(spinS(wi))
print("w_i:",np.round(wi,3))
print("l  exact  fact(uniform)  fact(exact w)")
for l in range(1,L): print(l, round(Sex[l-1],4), round(Su[l-1],4), round(Sw[l-1],4))
print("max|exact-uniform| =",np.abs(Sex-Su).max()," max|exact-exactw| =",np.abs(Sex-Sw).max(), " gap E1-E0 =",w[1]-w[0])
print("c_obc (CC fit l in [2,L-2]): exact",fit_c(Sex,L,False,2)," uniform",fit_c(Su,L,False,2)," exactw",fit_c(Sw,L,False,2))
