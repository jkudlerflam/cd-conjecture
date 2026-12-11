import sys, json, numpy as np, subprocess, os
CI=tuple(int(x) for x in os.environ.get('CI','0,3,1,2').split(','))
sys.path.insert(0,'/home/user/cd-conjecture/contrib/d8_fragility_20261211/rg')
from fragility import FermiSet
name=sys.argv[1]; W2=float(sys.argv[2])   # |2W|
V='/tmp/audit/sweep9/a/vroot/vertices/'
d=json.load(open(V+name)); n=int(d['n'])
T=np.array([[float(x) for x in r] for r in d['T_over_absT00_str']]); u=float(d['u_over_absT00']); chi=float(d['chi_over_absT00'])
Mm=np.eye(n)*u+0j
for i in range(n-1): Mm[i,i+1]=1j*chi; Mm[i+1,i]=-1j*chi
N=200000; ks=2*np.pi*(np.arange(N)+0.5)/N-np.pi
def eig(k):
    H=np.exp(1j*k)[:,None,None]*T+np.exp(-1j*k)[:,None,None]*T.T+Mm
    return np.linalg.eigh(H)
E,Q=eig(ks)
def chi00(q):
    E2,Q2=eig(ks+q); s=0
    for m in range(n):
        for m2 in range(n):
            ov=np.abs(np.conj(Q[:,0,m])*Q2[:,0,m2])**2
            s+=np.sum(np.where((E[:,m]<0)&(E2[:,m2]>0),ov/(E2[:,m2]-E[:,m]),0))+np.sum(np.where((E[:,m]>0)&(E2[:,m2]<0),ov/(E[:,m]-E2[:,m2]),0))
    return s/N
F=json.load(open('F_'+name)); G1=np.load('G_'+name.replace('.json','.npy'))
U=np.array([[complex(*z) for z in r] for r in F['U']]); k=np.array(F['k']); P=len(k)
cache={}
def Vq(q):
    q=round(float((q+np.pi)%(2*np.pi)-np.pi),12)
    if q not in cache: cache[q]=-0.5*W2**2*chi00(q)
    return cache[q]
Gi=np.zeros((P,)*4,complex)
for a in range(P):
  for b in range(P):
    for c in range(P):
      for e in range(P):
        if a==b or c==e: continue
        ff=lambda x,y: np.conj(U[x][1])*U[y][1]
        Gi[a,b,c,e]=Vq(k[a]-k[c])*ff(a,c)*ff(b,e)-Vq(k[a]-k[e])*ff(a,e)*ff(b,c)
fs=FermiSet(k,F['v'],u=U,Lambda=0.1,snap=1e-14)
lab=lambda a:('R' if F['v'][a]>0 else 'L')+str(a)
import itertools
idx=max(((a,b,c,e) for a,b,c,e in itertools.product(range(P),repeat=4) if fs.mis[a,b,c,e]>0 and fs.mis[a,b,c,e]<0.1), key=lambda z:-fs.mis[z]) if False else None
print("Cooper first-order per t^2:",G1[CI]," induced per t^4:",Gi[CI], " forward g03:",0)
mis=fs.mis; pos=mis[(mis>0)&(mis<0.1)]
lmax=np.log(0.1/pos.min())+1 if len(pos) else None
for t in [float(x) for x in (sys.argv[3].split(",") if len(sys.argv)>3 else ["1e-7","1e-6","1e-5","1e-4","1e-3"])]:
    G=t*t*np.where(mis<0.1,G1,0)+t**4*np.where(mis<0.1,Gi,0)
    r=fs.flow(G, lmax if lmax and not (False) else 1e7, 1.0)
    print("t=%.0e"%t,"ratio induced/first(Cooper)=%.3g"%(abs(t**2*Gi[CI]/G1[CI])),r['reason'],"l=%.4g"%r['l_end'])
