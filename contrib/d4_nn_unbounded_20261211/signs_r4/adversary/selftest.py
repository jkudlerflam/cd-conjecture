# self-test: d=4 Hubbard bond (0,up,dn,updn), JW within site, reproduce r3 numbers E(2,2) = -4.528 (L=6,N=4,U=4,OBC)
import numpy as np
from advtools import *
# local fermion ops: modes (up, dn) on site; basis 0=|0>,1=up,2=dn,3=updn; order up before dn
def local():
    cu=np.zeros((4,4)); cd=np.zeros((4,4))
    cu[0,1]=1; cu[2,3]=1      # c_up |up dn> = |dn>
    cd[0,2]=1; cd[1,3]=-1     # c_dn |up dn> = -|up>
    F=np.diag([1,-1,-1,1.])
    return cu,cd,F
cu,cd,F=local(); I=np.eye(4)
def bond(t=1,U=4):
    h=np.zeros((16,16))
    for c in (cu,cd):
        # c_i^dag c_j: (c^dag F) x c  (JW)
        A=np.kron(c.T@F, c); h+= -t*(A+A.T)
    nn=np.diag([0,0,0,1.])
    h+= U/2*(np.kron(nn,I)+np.kron(I,nn))
    return h
nu=[0,1,0,1]; nd=[0,0,1,1]
for (a,b) in [(4,0),(3,1),(2,2)]:
    B=sector_basis(4,6,[nu,nd],(a,b))
    w,_=lowest(chain_H(bond(),4,6,False,B),1); print((a,b),w[0])
