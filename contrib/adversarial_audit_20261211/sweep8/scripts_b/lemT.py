# independent Lemma-T feasibility residual, d=3 l=2 r=4 (m=3)
import numpy as np, itertools, sys
from scipy.optimize import minimize
d,l,r=3,2,int(sys.argv[1]) if len(sys.argv)>1 else 4
m=max(2,-(-(l-1+r)//l)); nq=l*m
def op_on(Qm,start,nq,r):
    # Q (2^r x 2^r) on qubits [start,start+r) of nq qubits (qubit 0 = most significant)
    return np.kron(np.kron(np.eye(2**start),Qm),np.eye(2**(nq-start-r)))
def kp(*a):
    out=np.array([[1.0+0j]])
    for x in a: out=np.kron(out,x)
    return out
def f(V):
    V,_=np.linalg.qr(V)
    Vm=kp(*([V]*m)); D=2**nq; K=d**m
    cols=[]
    for a in range(4**r):
        E=np.zeros(4**r,complex);E[a]=1;Qm=E.reshape(2**r,2**r)
        S=sum(op_on(Qm,p,nq,r) for p in range(l) if p+r<=nq)
        cols.append((S@Vm).ravel())
    nB=2**(l*(m-1))*d**(m-1)
    for a in range(nB):
        E=np.zeros(nB,complex);E[a]=1;B=E.reshape(2**(l*(m-1)),d**(m-1))
        cols.append((np.kron(B,V)-np.kron(V,B)).ravel())
    A=np.array(cols).T
    U,s,_=np.linalg.svd(A,full_matrices=False); U=U[:,s>1e-10*s[0]]
    num=den=0
    for a in range(d**4):
        E=np.zeros(d**4);E[a]=1;h=E.reshape(d*d,d*d)
        T=kp(kp(V,V)@h,*([V]*(m-2))).ravel()
        res=T-U@(U.conj().T@T); num+=np.vdot(res,res).real; den+=np.vdot(T,T).real
    return num/den
def fx(x): return f((x[:2**l*d]+1j*x[2**l*d:]).reshape(2**l,d))
# sanity: classical code {00,01,10}
V=np.zeros((4,3));V[0,0]=V[1,1]=V[2,2]=1
print('classical 00,01,10 r=%d f=%.5f'%(r,f(V)))
best=[]
for seed in range(3):
    rng=np.random.default_rng(seed); x0=rng.normal(size=2*2**l*d)
    res=minimize(fx,x0,method='BFGS',options={'maxiter':300})
    print('seed',seed,'f_min=%.5f'%res.fun,flush=True); best.append(res.fun)
