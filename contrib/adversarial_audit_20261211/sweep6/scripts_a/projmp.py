# high-precision projection (mp coefs from _str, mp Bloch vectors) vs float64 projection
import json,sys,numpy as np, mpmath as mp, itertools
V='/home/user/cd-conjecture/contrib/d8_fragility_20261211/'
mf=sys.argv[1]; d=json.load(open(V+'vertices/'+mf)); n=int(d['n'])
mp.mp.dps=int(sys.argv[2]) if len(sys.argv)>2 else 200
T=mp.matrix([[mp.mpf(x) for x in r] for r in d['T_over_absT00_str']]); u=mp.mpf(str(d['u_over_absT00']))
M=mp.eye(n)*u
F=json.load(open(V+'rg/fermi_'+mf.replace('.json','').replace('model_','model_')+'.json')) if False else json.load(open(V+'rg/fermi_'+mf))
pts=[]
for ks in F['k_str']:
    k0=mp.mpf(ks)
    # polish root of det h(k)
    f=lambda k: mp.det(mp.expj(k)*T+M+T.T*mp.expj(-k)).real
    k0=mp.findroot(f,k0,tol=mp.mpf(10)**(-mp.mp.dps+10))
    E,Q=mp.eighe(mp.expj(k0)*T+M+T.T*mp.expj(-k0)); i=min(range(n),key=lambda i:abs(E[i])); psi=Q[:,i]
    jm=max(range(n),key=lambda i:abs(psi[i])); psi=psi*abs(psi[jm])/psi[jm]
    pts.append((k0,[psi[j] for j in range(n)]))
P=len(pts)
terms=[(S,Sp,mp.mpf(c)) for S,Sp,c in d['H4_normal_ordered_over_absT00_str'] if len(S)==2]
def phi(a,p):
    c,o=(0,p) if p<n else (1,p-n)
    return mp.expj(pts[a][0]*c)*pts[a][1][o]
# compare selected entries: all exactly resonant pair combos
Ff=np.array([[complex(*z) for z in r] for r in F['psi']]); kf=np.array(F['k'])
def phif(a,p):
    c,o=(0,p) if p<n else (1,p-n)
    return np.exp(1j*kf[a]*c)*Ff[a][o]
termsf=[(S,Sp,c) for S,Sp,c in d['H4_normal_ordered_over_absT00'] if len(S)==2]
for (a,b,c,e) in [(0,P-1,1,P-2),(0,P-1,0,P-1),(1,P-2,1,P-2),(0,1,0,1),(0,P-2,0,P-2)]:
    g=mp.mpc(0); gf=0j
    for S,Sp,co in terms:
        g+=co*(mp.conj(phi(a,S[0])*phi(b,S[1]))-mp.conj(phi(b,S[0])*phi(a,S[1])))*(phi(c,Sp[0])*phi(e,Sp[1])-phi(e,Sp[0])*phi(c,Sp[1]))
    for S,Sp,co in termsf:
        gf+=co*(np.conj(phif(a,S[0])*phif(b,S[1]))-np.conj(phif(b,S[0])*phif(a,S[1])))*(phif(c,Sp[0])*phif(e,Sp[1])-phif(e,Sp[0])*phif(c,Sp[1]))
    print((a,b,c,e),'mp',mp.nstr(g,10),' float',gf, ' relerr %.2e'%(abs(complex(g)-gf)/abs(complex(g))))
print("u0 weights (mp):",[mp.nstr(abs(p[1][0])**2,5) for p in pts])
