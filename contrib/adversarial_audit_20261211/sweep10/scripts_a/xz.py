import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
X=sp.csr_matrix([[0,1],[1,0]]);Z=sp.csr_matrix([[1,0],[0,-1]]);I=sp.identity(2,format='csr')
def op(ops,L):
    r=sp.identity(1,format='csr')
    for k in range(L): r=sp.kron(r,ops.get(k,I),format='csr')
    return r
for L in [8,10,12]:
  for pbc in [0,1]:
    H=sum(op({j:X,(j+1)%L:Z},L) for j in range(L if pbc else L-1))
    w=np.linalg.eigvalsh(H.toarray()) if L<=10 else sl.eigsh(H,k=40,which='SA')[0]
    w=np.sort(w);print(L,"pbc" if pbc else "obc","E0",round(w[0],6),"GS deg",int(np.sum(abs(w-w[0])<1e-8)), "gap*L",round((w[w>w[0]+1e-8][0]-w[0])*L,4))
