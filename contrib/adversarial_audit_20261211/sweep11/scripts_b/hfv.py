# own code: Fermi points, velocities, forward vertex, and first-order HF (piecewise Gauss-Legendre, mpmath)
import json,sys,itertools,time
import mpmath as mp, numpy as np
D='/home/user/cd-conjecture/contrib/d8_chiral_stability_20261211/nscaling/data/'
n,e=int(sys.argv[1]),int(sys.argv[2]); NG=int(sys.argv[3]) if len(sys.argv)>3 else 40
mp.mp.dps=int(sys.argv[4]) if len(sys.argv)>4 else 30+8*n
f=json.load(open(D+f'fermi_chiral_n{n}_e{e}_bpi_3.json'))
m=json.load(open(D+'model_chiralrail_n%d%s.json'%(n,'' if n<4 else '_arb')))
T=mp.matrix([[mp.mpf(x) for x in r] for r in m['T_over_absT00_str']])
u=mp.mpf(10)**(-e); chi=mp.mpf(f['chi_over_absT00'])
M=mp.matrix(n,n)
for i in range(n):
    M[i,i]=u
    if i+1<n: M[i,i+1]=1j*chi; M[i+1,i]=-1j*chi
H=lambda k: mp.expj(k)*T+M+mp.expj(-k)*T.T
# own Fermi points: refine each k_str root of the band nearest 0
pts=[]
for ks in f['k_str']:
    k0=mp.mpf(ks)
    def g(k):
        E,Q=mp.eighe(H(k)); return min([mp.re(x) for x in E],key=abs)
    k1=mp.findroot(g,k0,tol=mp.mpf(10)**(-mp.mp.dps+10))
    E,Q=mp.eighe(H(k1)); i=min(range(n),key=lambda i:abs(E[i])); psi=Q[:,i]
    h=mp.mpf(10)**(-mp.mp.dps//3)
    v=(g(k1+h)-g(k1-h))/(2*h)
    pts.append((k1,v,psi))
pts.sort(key=lambda p:p[0])
P=len(pts)
print('n e',n,e,'P',P,'vs',[mp.nstr(p[1],4) for p in pts])
print('k diff vs file:',max(abs(p[0]-mp.mpf(s)) for p,s in zip(pts,sorted(f['k_str'],key=mp.mpf))))
print('vhat min/max %.3e %.3e'%(min(abs(float(p[1])) for p in pts),max(abs(float(p[1])) for p in pts)))
# correlators by piecewise GL
x,w=np.polynomial.legendre.leggauss(NG); x=[mp.mpf(str(a)) for a in x]; w=[mp.mpf(str(a)) for a in w]
edges=[-mp.pi]+[p[0] for p in pts]+[mp.pi]
C={r:mp.matrix(n,n) for r in (-1,0,1)}
t0=time.time()
for a,b in zip(edges[:-1],edges[1:]):
    for xi,wi in zip(x,w):
        k=(a+b)/2+(b-a)/2*xi
        E,Q=mp.eighe(H(k))
        for bb in range(n):
            if mp.re(E[bb])<0:
                for p in range(n):
                    for q in range(n):
                        val=Q[q,bb]*mp.conj(Q[p,bb])*wi*(b-a)/2/(2*mp.pi)
                        for r in (-1,0,1): C[r][p,q]+=mp.expj(k*r)*val
print('occ-1/2:',[mp.nstr(mp.re(C[0][p,p])-0.5,5) for p in range(n)],'time %.0fs'%(time.time()-t0))
mode=lambda mm:(0,mm) if mm<n else (1,mm-n)
corr=lambda A,B: C[B[0]-A[0]][A[1],B[1]]
def sigma(terms):
    S={r:mp.matrix(n,n) for r in (-1,0,1)}
    def add(c,A,B): S[B[0]-A[0]][A[1],B[1]]+=c
    for Sx,Sp,cs in terms:
        c=mp.mpf(cs)
        if len(Sx)==1: add(c,mode(Sx[0]),mode(Sp[0]))
        elif len(Sx)==2:
            A,B=mode(Sx[0]),mode(Sx[1]); Cc,Dd=mode(Sp[1]),mode(Sp[0])   # c+A c+B c_Cc c_Dd ; <A Dd><B Cc> - <A Cc><B Dd>
            add(c*corr(A,Dd),B,Cc); add(c*corr(B,Cc),A,Dd); add(-c*corr(A,Cc),B,Dd); add(-c*corr(B,Dd),A,Cc)
    return S
terms=m['H4_normal_ordered_over_absT00_str']
S=sigma(terms)
dE=[]
for k,v,psi in pts:
    Sk=S[0]+S[1]*mp.expj(k)+S[-1]*mp.expj(-k)
    dE.append(mp.re((psi.H*Sk*psi)[0]))
wts=[1/abs(p[1]) for p in pts]; dmu=sum(a*b for a,b in zip(dE,wts))/sum(wts)
dk=[(a-dmu)/p[1] for a,p in zip(dE,pts)]
q4=min(abs(2*mp.asin(mp.sin((pts[a][0]+pts[b][0]-pts[c][0]-pts[d][0])/2))) for a in range(P) for b in range(a+1,P) for c in range(P) for d in range(c+1,P) if {a,b}!={c,d})
mx=max(abs(z) for z in dk)
print('HF: dmu',mp.nstr(dmu,6),'max dk_res',mp.nstr(mx,6),'q4',mp.nstr(q4,6),'dk/q',mp.nstr(mx/q4,4),'t_HF',mp.nstr(mp.sqrt(q4/4/mx),4))
# forward g2/g4 dimensionless vertex (two-body only)
U=[[complex(p[2][i]) for i in range(n)] for p in pts]; kk=[float(p[0]) for p in pts]; vv=[float(p[1]) for p in pts]
def phi(a,pm):
    c,o=mode(pm); return np.exp(1j*kk[a]*c)*U[a][o]
two=[(S_,Sp,float(c)) for S_,Sp,c in terms if len(S_)==2]
res={}
for a,b in itertools.combinations(range(P),2):
    G=0
    for S_,Sp,c in two:
        G+=c*(np.conj(phi(a,S_[0])*phi(b,S_[1]))-np.conj(phi(b,S_[0])*phi(a,S_[1])))*(phi(a,Sp[0])*phi(b,Sp[1])-phi(b,Sp[0])*phi(a,Sp[1]))
    dl=abs(G)/(2*np.pi*abs(vv[a]*vv[b]))**0.5 if False else abs(G)/(2*np.pi*(abs(vv[a]*vv[b]*vv[a]*vv[b]))**0.25)
    key='g2' if vv[a]*vv[b]<0 else 'g4'; res[key]=max(res.get(key,0),dl)
print('forward dimless per t^2:',{k:'%.3e'%v for k,v in res.items()})
