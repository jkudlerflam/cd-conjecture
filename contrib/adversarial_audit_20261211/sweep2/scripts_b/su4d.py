import numpy as np, scipy.sparse.linalg as sla, sys
def E(a,b):
    m=np.zeros((4,4));m[a,b]=1;return m
def bond(D):
    h=sum(np.kron(E(a,b),E(b,a)) for a in range(4) for b in range(4) if a!=b)
    return h+D*sum(np.kron(E(a,a),E(a,a)) for a in range(4))
L=8;d=4
for D in [float(x) for x in sys.argv[1:]]:
    h4=bond(D).reshape(4,4,4,4)
    def mv(x):
        p=x.reshape([d]*L);o=np.zeros_like(p)
        for i in range(L):
            j=(i+1)%L;t=np.tensordot(h4,p,axes=([2,3],[i,j]));o+=np.moveaxis(t,[0,1],[i,j])
        return o.ravel()
    op=sla.LinearOperator((d**L,)*2,matvec=mv,dtype=float)
    w=np.sort(sla.eigsh(op,k=6,which='SA',tol=1e-10)[0])
    print('Delta',D,'L=8 lowest',np.round(w,5),' ferro product energy',D*L)
