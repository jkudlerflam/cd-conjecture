# independent projection of H4 two-body terms onto Fermi points; own Bloch data
import json,sys,numpy as np, mpmath as mp, itertools
V='/home/user/wt/adversary2/contrib/d8_fragility_20261211/'
mf=sys.argv[1]; d=json.load(open(V+'vertices/'+mf)); n=int(d['n'])
mp.mp.dps=80
T=mp.matrix([[mp.mpf(x) for x in r] for r in d['T_over_absT00_str']]); u=mp.mpf(str(d['u_over_absT00'])); chi=mp.mpf(str(d['chi_over_absT00']))
M=mp.matrix(n,n)
for i in range(n):
    M[i,i]=u
    if i+1<n: M[i,i+1]=1j*chi; M[i+1,i]=-1j*chi
def H(k): return mp.expj(k)*T+M+T.T*mp.expj(-k)
def emin(k):
    E,Q=mp.eighe(H(k)); return E
# find zeros by scanning each band
pts=[]
N=4000
ks=[-mp.pi+2*mp.pi*j/N for j in range(N+1)]
Es=[sorted([mp.re(e) for e in emin(k)]) for k in ks]
for b in range(n):
    for j in range(N):
        if Es[j][b]*Es[j+1][b]<0:
            f=lambda k: sorted([mp.re(e) for e in emin(k)])[b]
            k0=mp.findroot(f,(ks[j],ks[j+1]),solver='anderson')
            E,Q=mp.eighe(H(k0)); i=min(range(n),key=lambda i:abs(E[i])); psi=Q[:,i]
            h=mp.mpf(10)**-25; v=(f(k0+h)-f(k0-h))/(2*h)
            jm=max(range(n),key=lambda i:abs(psi[i])); psi=psi*abs(psi[jm])/psi[jm]
            pts.append((k0,v,[complex(psi[i]) for i in range(n)]))
pts.sort(key=lambda p:p[0])
k=np.array([float(p[0]) for p in pts]); v=np.array([float(p[1]) for p in pts]); U=np.array([p[2] for p in pts])
P=len(k)
print("k",k); print("v",v); print("|u|^2",np.abs(U)**2)
def phi(a,p):
    c,o=(0,p) if p<n else (1,p-n)
    return np.exp(1j*k[a]*c)*U[a][o]
G=np.zeros((P,)*4,complex)
for S,Sp,c in d['H4_normal_ordered_over_absT00']:
    if len(S)!=2: continue
    for a,b,cc,dd in itertools.product(range(P),repeat=4):
        G[a,b,cc,dd]+=c*(np.conj(phi(a,S[0])*phi(b,S[1]))-np.conj(phi(b,S[0])*phi(a,S[1])))*(phi(cc,Sp[0])*phi(dd,Sp[1])-phi(dd,Sp[0])*phi(cc,Sp[1]))
mis=lambda a,b,c,e: abs(float(2*mp.asin(mp.sin((pts[a][0]+pts[b][0]-pts[c][0]-pts[e][0])/2))))
np.save('G_'+mf.replace('.json','.npy'),G); json.dump(dict(k=k.tolist(),v=v.tolist(),U=[[ [z.real,z.imag] for z in r] for r in U]),open('F_'+mf,'w'))
den=lambda a,b,c,e: 2*np.pi*(abs(v[a]*v[b]*v[c]*v[e]))**0.25
lab=lambda a:('R' if v[a]>0 else 'L')+str(a)
for a,b in itertools.combinations(range(P),2):
  for c,e in itertools.combinations(range(P),2):
    if (a,b)<=(c,e):
      q=mis(a,b,c,e)
      if q<0.1 and abs(G[a,b,c,e])>1e-30: print(lab(a)+lab(b)+'<-'+lab(c)+lab(e),'q=%.3g'%q,'Gam=%.5g%+.5gj'%(G[a,b,c,e].real,G[a,b,c,e].imag),'dimless=%.5g'%(abs(G[a,b,c,e])/den(a,b,c,e)))
