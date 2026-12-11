# own code: (1) local orbital susceptibilities chi_jj(q) of free chiral-rail band; (2) first-order Fermi shifts from t^14 one-body terms
import json, sys, numpy as np, itertools
D='/home/user/cd-conjecture/contrib/d8_chiral_stability_20261211/nscaling/data/'
def load(n,e):
    f=json.load(open(D+f'fermi_chiral_n{n}_e{e}_bpi_3.json'))
    mf='model_chiralrail_n%d%s.json'%(n,'' if n<4 else '_arb')
    m=json.load(open(D+mf))
    return f,m
def symbol(m,f,k):
    n=m['n'];T=np.array([[float(x) for x in r] for r in m['T_over_absT00_str']])
    u=float(f['u_over_absT00']);chi=float(f['chi_over_absT00'])
    J=np.diag(np.ones(n-1),1)-np.diag(np.ones(n-1),-1)
    return np.exp(1j*k)*T+np.exp(-1j*k)*T.T+u*np.eye(n)+1j*chi*J
def h1(m,k):
    n=m['n'];M=np.zeros((2*n,2*n))
    for S,Sp,c in m['H4_normal_ordered_over_absT00_str']:
        if len(S)==1: M[S[0],Sp[0]]+=float(c)
    return M[:n,:n]+M[n:,n:]+np.exp(1j*k)*M[:n,n:]+np.exp(-1j*k)*M[n:,:n], M
def chi(m,f,j,qs,N=4000):
    ks=2*np.pi*(np.arange(N)+0.5)/N
    E=[];U=[]
    for k in ks:
        e,v=np.linalg.eigh(symbol(m,f,k));E.append(e);U.append(v)
    E=np.array(E);U=np.array(U)
    out=[]
    for q in qs:
        s=int(round(q/(2*np.pi)*N))
        tot=0
        for i in range(N):
            i2=(i+s)%N
            for a in range(m['n']):
                for b in range(m['n']):
                    if E[i,a]<0<E[i2,b] or E[i2,b]<0<E[i,a]:
                        w=abs(U[i,j,a])**2*abs(U[i2,j,b])**2
                        tot+=w/abs(E[i2,b]-E[i,a])
        out.append(tot/N)
    return out
n,e=int(sys.argv[1]),int(sys.argv[2])
f,m=load(n,e)
T=np.array(m['T_over_absT00']);print('diag T',np.diag(T))
H,M=h1(m,0.0)
print('one-body t^14 matrix (cell x | x+1):');print(np.array2string(M,precision=3))
# eigenvalues of symbol at k=pi, 0 to see gaps per band
for k in [0,np.pi/2,np.pi]:
    print('k',k,'bands',np.linalg.eigvalsh(symbol(m,f,k)))
if len(sys.argv)>3:
    for j in range(n):
        print('chi_%d%d(q) q=0.1,pi/2,pi:'%(j,j),chi(m,f,j,[0.1,np.pi/2,np.pi],N=int(sys.argv[3])))
# Fermi shifts
ks=np.array(f['k']);v=np.array(f['v']);psi=np.array([[a+1j*b for a,b in p] for p in f['psi']])
dE=np.array([np.real(np.conj(p)@h1(m,k)[0]@p) for k,p in zip(ks,psi)])
print('dE per t^2 at Fermi pts',dE)
P=len(ks)
procs=[]
for a,b in itertools.combinations(range(P),2):
    for c,d in itertools.combinations(range(P),2):
        if {a,b}=={c,d}: continue
        q=ks[a]+ks[b]-ks[c]-ks[d]; q=(q+np.pi)%(2*np.pi)-np.pi
        procs.append((abs(q),np.sign(q),a,b,c,d))
procs.sort()
for qa,sg,a,b,c,d in procs[:4]:
    dk=lambda mu: -(dE-mu)/v
    def dq(mu):
        x=dk(mu);return sg*(x[a]+x[b]-x[c]-x[d])
    # best mu (retune u) to null this process's shift, and mu=0
    d0=dq(0.0); d1=dq(1.0)-d0
    mus=np.linspace(dE.min(),dE.max(),2001)
    worst=[max(abs(dq(mu)) for (_,_,a2,b2,c2,d2) in [p for p in procs[:1]]) for mu in mus]
    print('proc',(a,b,c,d),'q=%.3e'%qa,'dq/t^2 (mu=0)=%.3e'%d0,'d(dq)/dmu=%.3e'%d1,
          't where |dq|=q/4 (mu=0): %.3e'%np.sqrt(qa/4/abs(d0)), ' mu=mean dE: %.3e'%np.sqrt(qa/4/abs(dq(dE.mean()))))
