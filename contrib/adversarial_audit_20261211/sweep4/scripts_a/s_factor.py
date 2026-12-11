# free band eps(k)=-cos k - 0.3 cos 2k at mu=0: compare s(T) with (pi/12) T B and (pi/6) T B
import numpy as np
k=np.linspace(-np.pi,np.pi,2_000_001)[:-1]; e=-np.cos(k)-0.3*np.cos(2*k)-0.1
dk=2*np.pi/len(k)
# Fermi points & velocities
s=np.sign(e); idx=np.where(s!=np.roll(s,-1))[0]
v=np.abs(np.sin(k[idx])+0.6*np.sin(2*k[idx])); B=np.sum(1/v)
for T in [1e-3,3e-3,1e-2]:
    x=e/T
    f=np.sum(np.minimum(e,0)-T*np.logaddexp(0,-np.abs(x)))*dk/(2*np.pi)
    e0=np.sum(np.minimum(e,0))*dk/(2*np.pi)
    nF=1/(1+np.exp(np.clip(x,-700,700)))
    ent=-np.sum(np.where(nF>0,nF*np.log(np.where(nF>0,nF,1)),0)+np.where(nF<1,(1-nF)*np.log(np.where(nF<1,1-nF,1)),0))*dk/(2*np.pi)
    print(f"T={T:g} (e0-f)/(pi T^2 B/12)={(e0-f)/(np.pi*T*T*B/12):.4f}  s/(pi T B/12)={ent/(np.pi*T*B/12):.4f}  [(e0-f)/T]/s={(e0-f)/T/ent:.4f}")
