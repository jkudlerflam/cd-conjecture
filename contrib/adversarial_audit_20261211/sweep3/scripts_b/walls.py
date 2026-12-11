import numpy as np, itertools, sys, importlib.util
import scipy.sparse as sp, scipy.sparse.linalg as sla
spec=importlib.util.spec_from_file_location('c','/home/user/cd-conjecture/contrib/d4_nn_unbounded_20261211/candidates/walls_ab_pair_d4.py')
m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
def mybond(VAB=4.0,VBA=4.0,**kw):
    H=m.bond(**kw); V=kw.get('V',4.0)
    # adjust diag of AB (2,3) and BA (3,2)
    H[2*4+3,2*4+3]+= V-VAB; H[3*4+2,3*4+2]+=V-VBA
    return H
def run(h,L,Nc,Nf,nev=3):
    states=[s for s in itertools.product(range(4),repeat=L) if sum(x>=2 for x in s)==Nc and sum(x in(1,3) for x in s)==Nf]
    idx={s:i for i,s in enumerate(states)}
    rows=[];cols=[];vals=[]
    nz=[(a,b,h[a,b]) for a in range(16) for b in range(16) if abs(h[a,b])>1e-14]
    for i,s in enumerate(states):
        for j in range(L):
            j2=(j+1)%L; b=4*s[j]+s[j2]
            for a,bb,v in nz:
                if bb!=b: continue
                t=list(s); t[j]=a//4; t[j2]=a%4; t=tuple(t)
                rows.append(idx[t]);cols.append(i);vals.append(v)
    H=sp.csr_matrix((vals,(rows,cols)),shape=(len(states),)*2)
    w,V=sla.eigsh(H,k=nev,which='SA')
    o=np.argsort(w);w=w[o];V=V[:,o]
    runs=np.array([sum(1 for j in range(L) if s[j]>=2 and s[j-1]<2) for s in states])
    deg=np.sum(w<w[0]+1e-8)
    p=np.sum(np.abs(V[:,:deg])**2,axis=1)/deg
    return w, {r:round(p[runs==r].sum(),4) for r in sorted(set(runs))}, len(states)
for L,Nc,Nf in [(8,4,2),(10,4,3)]:
    for lab,kw in [('default',{}),('VBA=0',dict(VBA=0.0)),('VBA=-2(repulsive +2)',dict(VBA=-2.0)),('V=2',dict(V=2.0,VAB=2.0,VBA=2.0))]:
        w,P,n=run(mybond(**kw),L,Nc,Nf)
        print(L,lab,n,'E0/L',round(w[0]/L,5),'E',np.round(w,4),P,flush=True)
