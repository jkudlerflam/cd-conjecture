import numpy as np, itertools
from scipy.linalg import expm
rng=np.random.default_rng(7)
N,dc,dd=3,3,2; d=dc+dd; da=1+dd
def herm(m): a=rng.normal(size=(m,m))+1j*rng.normal(size=(m,m)); return (a+a.conj().T)/2
def kron(ms):
    o=np.eye(1)
    for m in ms:o=np.kron(o,m)
    return o
# physical cell basis: code 0..dc-1, defect dc..d-1. Doubled cell: code(dc) x aux(da)
Z1=np.diag([1.]*dc+[0.]*dd)
Wc=np.zeros((dc*da,d))
for c in range(dc): Wc[c*da+0,c]=1
for j in range(dd): Wc[0*da+1+j,dc+j]=1
def emb(op,X,dl):
    return kron([np.eye(dl**X[0]),op,np.eye(dl**(N-1-X[-1]))])
sup=[[0],[1],[2],[0,1],[1,2]]
Hphys=np.zeros((d**N,)*2,complex); Ht=np.zeros(((dc*da)**N,)*2,complex)
# defect energies
for i in range(N):
    g=herm(dd); g=g-np.linalg.eigvalsh(g)[0]*np.eye(dd)+0.5
    Dp=np.zeros((d,d),complex); Dp[dc:,dc:]=g; Hphys+=emb(Dp,[i],d)
    Da=np.zeros((da,da),complex); Da[1:,1:]=g; Ht+=emb(np.kron(np.eye(dc),Da),[i],dc*da)
for X in sup:
    n=len(X); ZX=kron([Z1]*n); m=d**n
    kfull=ZX@herm(m)@ZX*0.4
    b=(np.eye(m)-ZX)@herm(m)@(np.eye(m)-ZX)*0.3
    o=ZX@(rng.normal(size=(m,m))+1j*rng.normal(size=(m,m)))@(np.eye(m)-ZX)*0.2; b=b+o+o.conj().T
    Hphys+=emb(kfull+b,X,d)
    # k restricted to code
    idx=[sum(c[t]*d**(n-1-t) for t in range(n)) for c in itertools.product(range(dc),repeat=n)]
    k=kfull[np.ix_(idx,idx)]
    # build k (x) 1 and k (x) Q on (code x aux)^n with per-cell ordering
    E0=np.diag([1.]+[0.]*dd)
    Q=np.eye(da**n)-kron([E0]*n)
    def place(cop,aop):
        big=np.kron(cop,aop); perm=list(itertools.chain(*[(i,n+i) for i in range(n)]))
        T=big.reshape([dc]*n+[da]*n+[dc]*n+[da]*n).transpose(perm+[2*n+p for p in perm])
        return T.reshape((dc*da)**n,(dc*da)**n)
    Ht+=emb(place(k,np.eye(da**n))-place(k,Q),X,dc*da)
    WX=kron([Wc]*n); Ht+=emb(WX@b@WX.conj().T,X,dc*da)
W=kron([Wc]*N)
print("HtW-WH",np.abs(Ht@W-W@Hphys).max())
for beta in [0.5,2,5]:
    a=np.trace(expm(-beta*Hphys)).real; b=np.trace(W@W.conj().T@expm(-beta*Ht)).real
    print(beta,a,b,abs(a-b)/a)
