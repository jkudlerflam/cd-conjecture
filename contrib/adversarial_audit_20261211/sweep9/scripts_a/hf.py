# own code: first-order Hartree-Fock (incl. bare one-body) t^14 shifts of chiral-rail Fermi points; Gauss-Legendre per Fermi piece
import json, sys, numpy as np, itertools
D='/home/user/cd-conjecture/contrib/d8_chiral_stability_20261211/nscaling/data/'
n,e=int(sys.argv[1]),int(sys.argv[2])
f=json.load(open(D+f'fermi_chiral_n{n}_e{e}_bpi_3.json'))
m=json.load(open(D+'model_chiralrail_n%d%s.json'%(n,'' if n<4 else '_arb')))
T=np.array([[float(x) for x in r] for r in m['T_over_absT00_str']])
u=float(f['u_over_absT00']);chi=float(f['chi_over_absT00'])
Jm=np.diag(np.ones(n-1),1)-np.diag(np.ones(n-1),-1)
h=lambda k: np.exp(1j*k)*T+np.exp(-1j*k)*T.T+u*np.eye(n)+1j*chi*Jm
kF=np.sort(np.array(f['k']))
edges=np.concatenate([[-np.pi],kF,[np.pi]])
x,w=np.polynomial.legendre.leggauss(int(sys.argv[3]) if len(sys.argv)>3 else 200)
G={r:np.zeros((n,n),complex) for r in (-1,0,1)}
for a,b in zip(edges[:-1],edges[1:]):
    if b-a<1e-300: continue
    km=(a+b)/2;occ=(np.linalg.eigvalsh(h(km))<0).sum()
    for xi,wi in zip(x,w):
        k=km+(b-a)/2*xi;E,U=np.linalg.eigh(h(k));idx=np.argsort(E)[:occ];Uo=U[:,idx]
        P=Uo@Uo.conj().T   # P[j,i]=<c+_i c_j>
        for r in G: G[r]+=wi*(b-a)/2/(2*np.pi)*np.exp(1j*k*r)*P.T  # G[r][i,j]=<c+_{x,i} c_{x+r,j}>
print('densities',np.real(np.diag(G[0])),' n_j-1/2:',np.real(np.diag(G[0]))-0.5)
cell=lambda p: p//n; orb=lambda p: p%n
corr=lambda p,q: G[cell(q)-cell(p)][orb(p),orb(q)]
M=np.zeros((2*n,2*n),complex);M1=np.zeros((2*n,2*n),complex)
for S,Sp,c in m['H4_normal_ordered_over_absT00_str']:
    c=float(c)
    if len(S)==1: M[S[0],Sp[0]]+=c;M1[S[0],Sp[0]]+=c
    elif len(S)==2:
        a_,b_=S;c_,d_=Sp  # c+a c+b c_{Sp1} c_{Sp0}: c_=Sp0, d_=Sp1
        M[b_,d_]+=c*corr(a_,c_);M[a_,c_]+=c*corr(b_,d_);M[b_,c_]-=c*corr(a_,d_);M[a_,d_]-=c*corr(b_,c_)
def hb(Mx,k): return Mx[:n,:n]+Mx[n:,n:]+np.exp(1j*k)*Mx[:n,n:]+np.exp(-1j*k)*Mx[n:,:n]
ks=np.array(f['k']);v=np.array(f['v']);psi=np.array([[a+1j*b for a,b in p] for p in f['psi']])
for lab,Mx in (('bare one-body',M1),('one-body+HF',M)):
    dE=np.array([np.real(np.conj(p)@hb(Mx,k)@p) for k,p in zip(ks,psi)])
    P=len(ks);best=[]
    procs=[]
    for a,b in itertools.combinations(range(P),2):
        for c,d in itertools.combinations(range(P),2):
            if {a,b}=={c,d}: continue
            q=ks[a]+ks[b]-ks[c]-ks[d]; q=(q+np.pi)%(2*np.pi)-np.pi; procs.append((abs(q),np.sign(q),a,b,c,d))
    procs.sort()
    # choose mu (retune u) minimizing the worst ratio |dq|/q over the 6 smallest processes
    def ratio(mu):
        dk=-(dE-mu)/v
        return max(abs(s*(dk[a]+dk[b]-dk[c]-dk[d]))/q for q,s,a,b,c,d in procs[:6])
    mus=np.linspace(dE.min()-abs(dE).max(),dE.max()+abs(dE).max(),4001);rs=[ratio(mu) for mu in mus];i=int(np.argmin(rs))
    print(lab,'dE/t^2 at kF:',np.array2string(dE,precision=4),' v:',np.array2string(v,precision=3))
    print('   q_min=%.3e; best-mu worst |dq|/q per t^2=%.3e -> t at |dq|=q/4: %.3e (mu=0: %.3e)'%(procs[0][0],rs[i],np.sqrt(0.25/rs[i]),np.sqrt(0.25/ratio(0.0))))
