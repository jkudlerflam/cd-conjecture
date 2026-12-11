import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, itertools
m=12; q=3
N=q**m
idx=np.arange(N)
digs=[(idx//q**(m-1-i))%q for i in range(m)]
diag=np.zeros(N); rows=[];cols=[]
for i in range(m-1):
    a,b=digs[i],digs[i+1]
    same=(a==b)
    diag+= same*1.0 - 1.0   # P-1 on equal: 0, else -1 plus offdiag swap
    sw=idx+ (b-a)*q**(m-1-i) + (a-b)*q**(m-2-i)
    ns=~same; rows.append(idx[ns]); cols.append(sw[ns])
r=np.concatenate(rows); c=np.concatenate(cols)
H=sp.csr_matrix((np.ones(len(r)),(r,c)),shape=(N,N))+sp.diags(diag)
e=sla.eigsh(H,k=2,which='SA')[0]; print('E0',e)
