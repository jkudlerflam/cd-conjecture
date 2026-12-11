# static orbital-0 density susceptibility of the free band model; induced orbital-1 interaction -(2W t^2)^2 chi00(q)
import json,sys,numpy as np
V='/home/user/cd-conjecture/contrib/d8_fragility_20261211/vertices/'
d=json.load(open(V+sys.argv[1])); n=int(d['n'])
T=np.array([[float(x) for x in r] for r in d['T_over_absT00_str']]); u=d['u_over_absT00']; chi=d['chi_over_absT00']
M=np.eye(n)*u+0j
for i in range(n-1): M[i,i+1]=1j*chi; M[i+1,i]=-1j*chi
N=int(sys.argv[2]) if len(sys.argv)>2 else 200000
ks=2*np.pi*(np.arange(N)+0.5)/N-np.pi
def eig(k):
    H=np.exp(1j*k)[:,None,None]*T+np.exp(-1j*k)[:,None,None]*T.T+M
    return np.linalg.eigh(H)
E,Q=eig(ks)
n0=np.sum((E<0)[:,None,:]*np.abs(Q[:,:,:])**2,axis=2)[:,0].mean() if False else np.mean(np.sum(np.where(E<0,np.abs(Q[:,0,:])**2,0),axis=1))
print("<n0> =",n0,"  1-2<n0> =",1-2*n0, " <n1>=",np.mean(np.sum(np.where(E<0,np.abs(Q[:,1,:])**2,0),axis=1)))
for q in [1e-3,0.05,0.3,1.0,1.5,2.0,3.0]:
    E2,Q2=eig(ks+q)
    s=0
    for m in range(n):
        for mp_ in range(n):
            occ=(E[:,m]<0)&(E2[:,mp_]>0)
            ov=np.abs(np.conj(Q[:,0,m])*Q2[:,0,mp_])**2
            s+=np.sum(np.where(occ,ov/(E2[:,mp_]-E[:,m]),0))
            occ2=(E[:,m]>0)&(E2[:,mp_]<0)
            s+=np.sum(np.where(occ2,ov/(E[:,m]-E2[:,mp_]),0))
    print("q=%.3g chi00=%.4g"%(q,s/N))
