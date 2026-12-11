import numpy as np, itertools
from scipy.linalg import expm
rng=np.random.default_rng(7)
M=6
def jw(M):
    a=np.array([[0,1],[0,0]]);Z=np.diag([1,-1]);I=np.eye(2)
    cs=[]
    for j in range(M):
        ops=[Z]*j+[a]+[I]*(M-j-1); m=ops[0]
        for o in ops[1:]: m=np.kron(m,o)
        cs.append(m)
    return cs
c=jw(M); N=sum(x.conj().T@x for x in c); P=expm(1j*np.pi*N).real.round()
def ring(J,s,mu):
    h=np.zeros((J,J));
    for x in range(J-1): h[x,x+1]=h[x+1,x]=-1
    h[J-1,0]=h[0,J-1]=-1*(-s)
    return h-mu*np.eye(J)
s=+1; # antiperiodic space: levels -2cos(pi(2j+1)/6) - mu ; choose mu to make one level 1e-9
e0=np.linalg.eigvalsh(ring(M,s,0)); mu=e0[2]-1e-9
h=ring(M,s,mu); eps,U=np.linalg.eigh(h); print("levels",eps)
H0=sum(h[i,j]*c[i].conj().T@c[j] for i in range(M) for j in range(M))
import sys; beta=float(sys.argv[1]); W=P@expm(-beta*H0)
def cy(y,t,dag):
    op=c[y].conj().T if dag else c[y]
    return expm(t*H0)@op@expm(-t*H0)
def Pf(A):
    n=A.shape[0]
    if n==0: return 1.0
    tot=0
    for j in range(1,n):
        idx=[k for k in range(1,n) if k!=j]
        tot+=(-1)**(j-1)*A[0,j]*Pf(A[np.ix_(idx,idx)])
    return tot
delta=1e-3; K1=np.abs(eps)>=delta; K0=~K1
# soft Fock space
m=K0.sum(); cs=jw(m) if m>0 else []
Ns=sum(x.conj().T@x for x in cs); Ps=expm(1j*np.pi*Ns).real.round()
es=eps[K0]; Hs=sum(es[i]*cs[i].conj().T@cs[i] for i in range(m))
Z1P=np.prod(1-np.exp(-beta*eps[K1]))
def hardpair(x1,x2):
    # x=(y,t,dag); omega_P(x1^(1) x2^(1)) sum over hard k
    (y1,t1,d1),(y2,t2,d2)=x1,x2; val=0
    for k in np.where(K1)[0]:
        e=eps[k]; u1=U[y1,k]; u2=U[y2,k]
        if not d1 and d2: val+=u1*u2*np.exp(-(t1-t2)*e)/(1-np.exp(-beta*e))
        if d1 and not d2: val+=u1*u2*(-np.exp(-beta*e))*np.exp((t1-t2)*e)/(1-np.exp(-beta*e))
    return val
def softop(x):
    y,t,d=x; op=sum(U[y,k2]*(np.exp(t*es[i])*cs[i].conj().T if d else np.exp(-t*es[i])*cs[i]) for i,k2 in enumerate(np.where(K0)[0]))
    return op
worst=0
for trial in range(20):
    r=4; xs=[(int(rng.integers(M)),float(rng.uniform(0,beta)),bool(rng.integers(2))) for _ in range(r)]
    lhs=np.trace(W@np.linalg.multi_dot([cy(*x) for x in xs]))
    rhs=0
    for S in itertools.chain.from_iterable(itertools.combinations(range(r),q) for q in range(0,r+1,2)):
        rest=[i for i in range(r) if i not in S]
        kap=(-1)**sum(1 for i in S for j in rest if i<j)
        A=np.zeros((len(rest),len(rest)))
        for a in range(len(rest)):
            for b in range(a+1,len(rest)):
                A[a,b]=hardpair(xs[rest[a]],xs[rest[b]]); A[b,a]=-A[a,b]
        sop=np.eye(2**m)
        for i in S: sop=sop@softop(xs[i])
        rhs+=kap*Pf(A)*np.trace(Ps@expm(-beta*Hs)@sop)
    rhs*=Z1P
    scale=np.trace(expm(-beta*H0))
    worst=max(worst,abs(lhs-rhs)/scale)
print("m soft",m,"Z_0P (unsplit)",np.prod(1-np.exp(-beta*eps)),"worst |lhs-rhs|/Z_A",worst)
