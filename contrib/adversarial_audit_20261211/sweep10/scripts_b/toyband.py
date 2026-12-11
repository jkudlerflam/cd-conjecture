import numpy as np
from scipy.optimize import brentq
def eps(k,phi): return -2*np.cos(k)+2*np.cos(2*k-phi)
for phi in [0,0.05,0.1,0.125,0.15,0.175,0.2,0.25,0.3,0.37,0.45]:
    K=np.linspace(-np.pi,np.pi,2000001)[:-1]; e=eps(K,phi)
    mu=np.sort(e)[len(K)//4]
    # fermi points: sign changes of e-mu
    s=np.sign(e-mu); idx=np.where(s[1:]!=s[:-1])[0]
    kf=[brentq(lambda k:eps(k,phi)-mu,K[i],K[i+1]) for i in idx]
    kf=sorted(set(np.round(kf,9)))
    E=e[e<mu].sum()/len(K)
    if len(kf)==4:
        k0,k1,k2,k3=kf; q=abs(k0+k3-k1-k2)
    else: q=None
    print(phi, np.round(kf,4), 'q=',q and round(q,4), 'E/site(full band)=',round(E,6))
