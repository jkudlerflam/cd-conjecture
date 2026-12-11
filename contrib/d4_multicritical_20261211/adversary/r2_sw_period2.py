# Independent 2nd-order degenerate PT for period-2 qubit chain (bitstring implementation, particle=1).
import numpy as np, itertools, sys
def build(L, do,de,po,pe,Jo,Je):
    """returns dict: config->H0, and list of off-diag (from,to,amp). particle=1 (down spin).
    bond j (j,j+1): type o if j even (site0=A). Spin conventions: s- creates particle.
    term d s+_j s-_{j+1}: removes particle at j, creates at j+1 -> amplitude d for j->j+1 move.
    conj(d) for j+1->j. p s+s+ annihilates pair amp p ; conj(p) s-s- creates pair amp conj(p)."""
    Js=[Jo if j%2==0 else Je for j in range(L-1)]
    ds=[do if j%2==0 else de for j in range(L-1)]
    ps=[po if j%2==0 else pe for j in range(L-1)]
    h=[(Js[j-1] if j>0 else 0)+(Js[j] if j<L-1 else 0) for j in range(L)]
    def E0(c):
        z=[1-2*b for b in c]
        e=sum(Js[j]*(z[j]*z[j+1]-1) for j in range(L-1))
        e+=sum(-h[j]*(z[j]-1) for j in range(L))
        return e
    def T(c):
        out=[]
        for j in range(L-1):
            a,b=c[j],c[j+1]
            if a==1 and b==0: n=list(c); n[j]=0;n[j+1]=1; out.append((tuple(n),ds[j]))
            if a==0 and b==1: n=list(c); n[j]=1;n[j+1]=0; out.append((tuple(n),np.conj(ds[j])))
            if a==0 and b==0: n=list(c); n[j]=1;n[j+1]=1; out.append((tuple(n),np.conj(ps[j])))
            if a==1 and b==1: n=list(c); n[j]=0;n[j+1]=0; out.append((tuple(n),ps[j]))
        return out
    return E0,T
def amp2(L,par,cin,cout):
    """<cout|Heff|cin> second order (both in P, E0=0)."""
    E0,T=build(L,*par)
    assert abs(E0(cin))<1e-12 and abs(E0(cout))<1e-12
    tot=0
    for (m,a) in T(cin):
        if any(m[j]&m[j+1] for j in range(L-1)):
            for (f,b) in T(m):
                if f==cout: tot+= b*a/(0-E0(m))
    first=sum(a for (f,a) in T(cin) if f==cout)
    return first+tot
def coeffs(par,L=9):
    a=2 if 2%2==0 else 3  # A site index 2 (even=A), B=3
    vac=tuple([0]*L)
    def one(i):
        c=[0]*L;c[i]=1;return tuple(c)
    def two(i,j):
        c=[0]*L;c[i]=1;c[j]=1;return tuple(c)
    E0v=amp2(L,par,vac,vac)
    out={}
    for nm,(i,j) in dict(AA=(2,4),BB=(3,5)).items():
        out['D_'+nm]=amp2(L,par,vac,two(i,j))   # spin amplitude; JW sign common to both paths
    for nm,(i,j) in dict(tAA=(2,4),tBB=(3,5),tAB=(2,3),tBA=(3,4),tA3=(2,5)).items():
        out[nm]=amp2(L,par,one(i),one(j))
    out['eA']=amp2(L,par,one(2),one(2))-E0v; out['eB']=amp2(L,par,one(3),one(3))-E0v
    return out
if __name__=="__main__":
    dl=3/16
    tests={'uniform':(dl,dl,1,-1,1,1),
     'r=0.8 surface':(dl,0.8*dl,1,-0.8,1,1),
     'pe=-0.9':(dl,dl,1,-0.9,1,1),
     'Je=1.2 (pe=-1)':(dl,dl,1,-1,1,1.2),
     'Je=1.2, de=do*Jo/Je':(dl,dl/1.2,1,-1,1,1.2),
     'Je=1.5, pe=-0.8, de=do*0.8*Jo/Je':(dl,dl*0.8/1.5,1,-0.8,1,1.5),
     'complex: po=e^{ia},pe=-e^{ia},d real':(dl,dl,np.exp(0.7j),-np.exp(0.7j),1,1),
     'complex do=dl e^{ib}, de=dl e^{-ib}, pe=-1':(dl*np.exp(0.4j),dl*np.exp(-0.4j),1,-1,1,1),
    }
    for k,p in tests.items():
        c=coeffs(p)
        print(f"{k:45s}", {n:np.round(v,6) for n,v in c.items()})
        print("   prediction D_AA ~ -(conj po de/Jo + conj pe conj do/Je)/4 =", np.round(-(np.conj(p[2])*p[1]/p[4]+np.conj(p[3])*np.conj(p[0])/p[5])/4,6))
