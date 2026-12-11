"""Independent check of the SANITY line of candidates/walls_ab_pair_d4.py (bond() used as input data only):
ring L=10, sector N_c=#A+#B=2, N_f=#1+#B=4; ground energy and weight on configs with an adjacent AB/BA pair."""
import numpy as np, itertools, importlib.util
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
spec=importlib.util.spec_from_file_location('w','../candidates/walls_ab_pair_d4.py'); w=importlib.util.module_from_spec(spec); spec.loader.exec_module(w)
h=w.bond(); L=10
states=[s for s in itertools.product(range(4),repeat=L) if sum(x>=2 for x in s)==2 and sum(x in (1,3) for x in s)==4]
idx={s:i for i,s in enumerate(states)}; rr=[];cc=[];vv=[]
for s,i in idx.items():
    for j in range(L):
        jj=(j+1)%L; col=4*s[j]+s[jj]
        for row in np.nonzero(np.abs(h[:,col])>1e-14)[0]:
            t=list(s); t[j],t[jj]=divmod(row,4); t=tuple(t)
            assert t in idx, "sector leak"
            rr.append(idx[t]);cc.append(i);vv.append(h[row,col])
H=coo_matrix((vv,(rr,cc)),shape=(len(states),)*2).tocsr()
e,v=eigsh(H,k=1,which='SA')
wt=sum(abs(v[i,0])**2 for s,i in idx.items() if any({s[j],s[(j+1)%L]}=={2,3} for j in range(L)))
print("dim",len(states),"E0",e[0],"pair weight",wt)
