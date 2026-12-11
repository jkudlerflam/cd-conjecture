import numpy as np, itertools
from scipy.optimize import minimize_scalar
f=lambda hz,nf: 2*hz-4+nf*(1/(hz-1)-1/(2*hz))
print("nf=1 hz=1.74:",f(1.74,1))
r=minimize_scalar(lambda h:f(h,3),bounds=(1.0001,5),method='bounded'); print("nf=3 min f:",r.fun,"at hz",r.x)
# independent 2nd-order PT on open chain, site states 0,1,2,3, particle language bond as in V4 text
def pt(L,hz,Vzz=1.0,dl=3/16,Jx=1.0,nf=3,Delta=1.0):
    V=4*Vzz; e0=2*(hz-2*Vzz)
    def E0(c):
        n=[1 if x>0 else 0 for x in c]
        # on-site: interior sites e0, edge sites only one bond -> e0/2 ; use bond-sum form
        e=sum((e0/2)*(n[j]+n[j+1])+V*n[j]*n[j+1] for j in range(L-1))
        return e
    def T(c):
        out=[]
        for j in range(L-1):
            a,b=c[j],c[j+1]
            if a==0 and b==0:
                for f_ in range(1,nf+1): out.append((j,f_,f_,1j*Delta))
            if a>0 and a==b: out.append((j,0,0,-1j*Delta))
            if a>0 and b==0: out.append((j,0,a,1j*dl))     # -i dl(|a0><0a| - h.c.): <0a|h|a0> = +i dl
            if a==0 and b>0: out.append((j,b,0,-1j*dl))
            if a>0 and b>0 and a!=b: out.append((j,b,a,Jx))
        res=[]
        for (j,x,y,amp) in out:
            n=list(c); n[j]=x; n[j+1]=y; res.append((tuple(n),amp))
        return res
    def blk(c): return any(c[j]>0 and c[j+1]>0 for j in range(L-1))
    def amp(cin,cout):
        Ein=E0(cin); tot=sum(a for (m,a) in T(cin) if m==cout)
        for (m,a) in T(cin):
            if blk(m):
                for (f2,b) in T(m):
                    if f2==cout: tot+=a*b/(Ein-E0(m))
        return tot
    vac=tuple([0]*L)
    Ev=[]
    for L_ in [L]: Ev=amp(vac,vac)+E0(vac)
    one=lambda i,f_=1: tuple(f_ if k==i else 0 for k in range(L))
    m=L//2
    E1=amp(one(m),one(m))+E0(one(m))
    t2=amp(one(m),one(m+2)); t1=amp(one(m),one(m+1))
    return dict(vac_per_bond=Ev/(L-1), cost=E1-Ev, t2=t2, t1=t1,
                pred_t2=-Delta**2/(2*V+2*e0), pred_vac=-nf*Delta**2/(V+2*e0),
                pred_cost=e0+nf*Delta**2*(4/(V+2*e0)-2/(2*V+2*e0)))
for hz in [1.2,1.74,2.0]:
    for nf in [1,3]:
        print(hz,nf,{k:np.round(v,5) for k,v in pt(9,hz,nf=nf).items()})
