import numpy as np, itertools, sys
from scipy.sparse import lil_matrix, csr_matrix
from scipy.sparse.linalg import eigsh
from math import factorial
def basis(L,content):
    m=len(content); 
    # generate all words with given content
    def rec(rem,pref):
        if sum(rem)==0: yield tuple(pref); return
        for a in range(m):
            if rem[a]:
                rem[a]-=1; pref.append(a)
                yield from rec(rem,pref)
                pref.pop(); rem[a]+=1
    return list(rec(list(content),[]))
def H(L,content,x,sG=1):
    B=basis(L,content); idx={b:i for i,b in enumerate(B)}
    rows=[];cols=[];vals=[]
    for i,b in enumerate(B):
        d=0.
        for j in range(L-1):
            a,c=b[j],b[j+1]
            if a==c: d+=x
            else:
                nb=list(b); nb[j],nb[j+1]=c,a
                rows.append(idx[tuple(nb)]);cols.append(i);vals.append(sG)
        rows.append(i);cols.append(i);vals.append(d)
    n=len(B)
    return csr_matrix((vals,(rows,cols)),shape=(n,n)),B
L=12
for x in (1.0,0.5,-0.5,-1.0):
    h,B=H(L,(4,4,4),x)
    w=eigsh(h,k=4,which='SA',tol=1e-12)[0]
    print('m3 L12 x',x,'dim',len(B),'E0..',np.round(np.sort(w),8))
