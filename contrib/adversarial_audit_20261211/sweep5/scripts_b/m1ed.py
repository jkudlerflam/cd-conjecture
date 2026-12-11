# Independent ED of toy M1 (neutral defects) with momentum; Casimir c extraction.
import numpy as np, itertools, sys, json
import scipy.sparse as sps
from scipy.sparse.linalg import eigsh
P=dict(tau=1.,V=0.5,lam=8.,eps=0.5,eps1=0.3,mu=0.3,mu1=0.2)
if len(sys.argv)>1: P.update(json.loads(sys.argv[1]))
D=2  # digit: 0,1(code), 2=D
def configs(J,N):
    out=[]
    for ones in itertools.combinations(range(J),N):
        rest=[i for i in range(J) if i not in ones]
        for bits in itertools.product([0,2],repeat=len(rest)):
            c=np.zeros(J,np.int8); c[list(ones)]=1; c[rest]=bits; out.append(c)
    return np.array(out)
def enc(C):
    J=C.shape[1]; return (C.astype(np.int64)*(3**np.arange(J)[::-1])).sum(1)
def reps(C):
    J=C.shape[1]
    codes=np.stack([enc(np.roll(C,-s,axis=1)) for s in range(J)],1)  # codes[:,s]= code of T^{-s}c
    m=codes.min(1); sh=codes.argmin(1)
    R=(codes==codes[:,[0]]).sum(1); R=J//R
    return m,sh,R
def bonds_terms(J,P):
    # list of (i,j, from(a,b), to(a,b), amp) two-site off-diagonal ; diagonal handled separately
    T=[]
    for i in range(J):
        j=(i+1)%J
        for (fa,fb,ta,tb,amp) in [(0,1,1,0,-P['tau']),(1,0,0,1,-P['tau']),
                                  (0,0,2,2,P['eps']),(2,2,0,0,P['eps']),
                                  (2,0,0,2,-P['mu']),(0,2,2,0,-P['mu']),
                                  (2,1,1,2,-P['mu1']),(1,2,2,1,-P['mu1'])]:
            T.append((i,j,fa,fb,ta,tb,amp))
    return T
def build(J,N,k):
    C=configs(J,N); m,sh,R=reps(C)
    sel=(sh==0)&(np.abs(np.exp(1j*k*R)-1)<1e-9)
    # representatives = configs whose own code is min (sh==0 picks one) 
    isrep=(enc(C)==m)
    RC=C[isrep]; RR=R[isrep]
    ok=np.abs(np.exp(1j*k*RR)-1)<1e-9
    RC=RC[ok]; RR=RR[ok]
    rc=enc(RC); index={c:i for i,c in enumerate(rc)}
    M=len(RC)
    # diagonal
    n1=(RC==1); nd=(RC==2)
    diag=P['V']*(n1*np.roll(n1,-1,1)).sum(1)+P['lam']*nd.sum(1)
    rows=[np.arange(M)];cols=[np.arange(M)];vals=[diag.astype(complex)]
    def add(newC,amp,mask):
        if not mask.any(): return
        a=np.nonzero(mask)[0]; NC=newC[mask]
        mm,ss,RRb=reps(NC)
        b=np.array([index.get(c,-1) for c in mm])
        g=b>=0
        # NC = T^{-ss} applied gives rep: NC rolled by -ss = rep -> NC = roll(rep, ss)
        ph=np.exp(1j*k*ss[g])*np.sqrt(RR[a[g]]/RRb[g])
        rows.append(b[g]);cols.append(a[g]);vals.append(amp*ph)
    for (i,j,fa,fb,ta,tb,amp) in bonds_terms(J,P):
        mask=(RC[:,i]==fa)&(RC[:,j]==fb)
        NC=RC.copy(); NC[:,i]=ta; NC[:,j]=tb
        add(NC,amp,mask)
    for i in range(J):
        for fa,ta in [(0,2),(2,0)]:
            mask=RC[:,i]==fa; NC=RC.copy(); NC[:,i]=ta; add(NC,P['eps1'],mask)
    H=sps.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(M,M))
    return H
def low(J,N,k,nev=2):
    H=build(J,N,k); 
    herr=abs(H-H.getH()).max()
    if H.shape[0]<400: e=np.linalg.eigvalsh(H.toarray())[:nev]
    else: e=eigsh(H,k=nev,which='SA',tol=1e-12)[0]
    return np.sort(e),herr
if __name__=="__main__":
    Js=[int(x) for x in (sys.argv[2].split(',') if len(sys.argv)>2 else "8,10,12".split(','))]
    res={}
    for J in Js:
        N=J//2
        e0,h=low(J,N,0.0,1); e1,_=low(J,N,2*np.pi/J,1)
        ep,_=low(J,N+1,0.0,1); em,_=low(J,N-1,0.0,1)
        # charge sector ground states might sit at other k: check k=pi too
        res[J]=dict(E0=e0[0],E1=e1[0],Ep=ep[0],Em=em[0],herm=h)
        print(J,res[J],flush=True)
    json.dump(res,open('/tmp/audit/sweep5/b/m1_%s.json'%P['lam'],'w'))
