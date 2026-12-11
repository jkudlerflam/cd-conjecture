import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
def E2(U,V,L,t=1.0):
    idx={};S=[]
    for i in range(L):
        for j in range(i,L): idx[(i,j)]=len(S);S.append((i,j))
    R=[];C=[];D=[]
    def occ(s):
        o={}
        for x in s: o[x]=o.get(x,0)+1
        return o
    for n,(i,j) in enumerate(S):
        o=occ((i,j))
        e=sum(U*m*(m-1)/2 for m in o.values())
        for x in o:
            if (x+1)%L in o: e+=V*o[x]*o[(x+1)%L]
        R.append(n);C.append(n);D.append(e)
        for x,m in o.items():
            for y in ((x+1)%L,(x-1)%L):
                my=o.get(y,0)
                amp=-t*np.sqrt(m*(my+1))
                new=[x if False else None]
                lst=[i,j]; lst.remove(x); lst.append(y); k=tuple(sorted(lst))
                R.append(idx[k]);C.append(n);D.append(amp)
    H=sp.csr_matrix((D,(R,C)),shape=(len(S),)*2)
    return sla.eigsh(H,k=1,which='SA')[0][0]
for L in [16,32,64,128,256]:
    print(L,'E2-2E1',round(E2(2.0,-0.8,L)+4.0,6),flush=True)
