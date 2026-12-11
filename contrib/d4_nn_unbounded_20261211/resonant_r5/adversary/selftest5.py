import numpy as np, sys
from adv5 import *
X=np.array([[0,1],[1,0.]]);Z=np.diag([1.,-1]);Y=np.array([[0,-1j],[1j,0]]);I=np.eye(2)
for name,h,cex in [("TFIM",-np.kron(Z,Z)-0.5*(np.kron(X,I)+np.kron(I,X)),0.5),
                   ("XX",np.real(np.kron(X,X)+np.kron(Y,Y)),1.0),
                   ("Heis",np.real(np.kron(X,X)+np.kron(Y,Y)+np.kron(Z,Z)),1.0)]:
    r,_=osr(h,2)
    out=[]
    for L in (12,16):
        H=build_H(h,2,L,pbc=True); w,v=ground(H)
        S=ent_profile(v[:,0],2,L); out.append((L,S,chord_c(S,L,True,lmin=2)))
    print(name,"r=",r,"chord",[round(o[2],3) for o in out],"mid",round(midc(out[0][1],12,out[1][1],16),3),"exact",cex)
