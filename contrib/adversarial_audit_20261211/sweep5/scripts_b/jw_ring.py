# Test Prop 4 string transport on a RING: s_{<x} vs code propagator with closing bond.
import numpy as np
from scipy.linalg import expm
L=5; x=2
sp=np.array([[0,1],[0,0]]); sm=sp.T; n1=np.diag([0,1.]); Z=np.diag([1,-1.]); I=np.eye(2)
def op(o,i):
    out=np.eye(1)
    for j in range(L): out=np.kron(out,o if j==i else I)
    return out
def hop(i,j): return -(op(sp,i)@op(sm,j)+op(sp,j)@op(sm,i))
bonds=[(i,(i+1)%L) for i in range(L)]
mu=0.3
H=sum(hop(i,j) for i,j in bonds)+mu*sum(op(n1,i) for i in range(L))
Hp=sum(hop(i,j) for i,j in bonds if x not in (i,j))+mu*sum(op(n1,i) for i in range(L) if i!=x)
s=np.eye(2**L)
for j in range(x): s=s@op(Z,j)   # (-1)^{N_<x}
print("||[s_<x, H']|| ring =",np.abs(s@Hp-Hp@s).max())
Hp_open=sum(hop(i,j) for i,j in bonds[:-1] if x not in (i,j))+mu*sum(op(n1,i) for i in range(L) if i!=x)
print("||[s_<x, H'_open]|| =",np.abs(s@Hp_open-Hp_open@s).max())
beta,t1,t2=3.0,0.7,2.2
A=lambda u,h: expm(-u*h)
spin=np.trace(A(beta-t2,H)@op(sp,x)@A(t2-t1,Hp)@op(sm,x)@A(t1,H))
# string-transported version: drop s ... s (claimed exact)
f1=s@op(sm,x); f2=op(sp,x)@s   # local fermion c_x, c_x^dag
trans=np.trace(A(beta-t2,H)@f2@A(t2-t1,Hp)@f1@A(t1,H))
# what it actually equals: s cancels only if H' commutes
print("spin trace",spin.real," transported (s dropped):", np.trace(A(beta-t2,H)@op(sp,x)@s@A(t2-t1,Hp)@s@op(sm,x)@A(t1,H)).real if False else None)
alt=np.trace(A(beta-t2,H)@op(sp,x)@(s@A(t2-t1,Hp)@s)@op(sm,x)@A(t1,H)).real
print("spin word:",spin.real,"  with s e^{-uH'} s (what Prop4 replaces it by after cancelling strings):",alt, " rel diff",abs(spin.real-alt)/abs(spin.real))
