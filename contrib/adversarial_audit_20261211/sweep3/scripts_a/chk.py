import numpy as np, sys
sys.argv=['x','0','0','1','0','x']
exec(open('ft.py').read().split("d=float(sys.argv[1])")[0])
from tenpy.algorithms.exact_diag import ExactDiag
L=6; d=0.125; h=1.755
M=FT(dict(L=L,bc_MPS='finite',bc_x='open',delta=d,h=h))
ed=ExactDiag(M); ed.build_full_H_from_mpo(); ed.full_diagonalization(); e1=np.sort(ed.E)
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
def op(o,j):
    m=np.array([[1.]]); 
    for k in range(L): m=np.kron(m,o if k==j else np.eye(2))
    return m
a,b=(1+d)/2,(1-d)/2
H=sum(a*op(X,j)@op(Y,j+1)+b*op(Y,j)@op(X,j+1)+op(Z,j)@op(Z,j+1) for j in range(L-1))-h*sum(op(Z,j) for j in range(L))
print(np.abs(np.sort(np.linalg.eigvalsh(H))-e1).max())
