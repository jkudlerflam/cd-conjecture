import numpy as np, itertools
L=5
sx=np.array([[0,1],[1,0]]);sy=np.array([[0,-1j],[1j,0]]);sz=np.diag([1.,-1]);I=np.eye(2)
def op(o,i):
    m=np.array([[1.]])
    for k in range(L): m=np.kron(m,o if k==i else I)
    return m
H=sum(op(sx,i)@op(sx,(i+1)%L)+op(sy,i)@op(sy,(i+1)%L) for i in range(L))
n=lambda i:(np.eye(2**L)-op(sz,i))/2
x=2
s=np.eye(2**L)
for i in range(x): s=s@(np.eye(2**L)-2*n(i))
P=np.eye(2**L)
for i in range(L): P=P@op(sz,i)
for sgn in (+1,-1):
    Pr=(np.eye(2**L)+sgn*P)/2
    C=Pr@(s@H-H@s)@Pr
    print('parity',sgn,'||P[s_<x,H]P||=',np.linalg.norm(C,2).round(4))
Hopen=sum(op(sx,i)@op(sx,i+1)+op(sy,i)@op(sy,i+1) for i in range(L-1))
print('open full commutator (expected nonzero, bulk hops at x-1,x):',np.linalg.norm(s@Hopen-Hopen@s,2).round(4))
Hcl=op(sx,L-1)@op(sx,0)+op(sy,L-1)@op(sy,0)
for sgn in (+1,-1):
    Pr=(np.eye(2**L)+sgn*P)/2
    print('closing bond only, parity',sgn, np.linalg.norm(Pr@(s@Hcl-Hcl@s)@Pr,2).round(4))
