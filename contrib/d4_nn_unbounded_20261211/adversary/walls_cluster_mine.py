"""Independent check of numerics/data/cand/walls_cluster.txt (default bond and V=2): sector (N_c,N_f) on a ring,
ground state over all momenta, probability that carriers form a single contiguous run."""
import numpy as np, itertools, importlib.util, sys
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
spec=importlib.util.spec_from_file_location('w','../candidates/walls_ab_pair_d4.py'); w=importlib.util.module_from_spec(spec); spec.loader.exec_module(w)
def run(kw,L,Nc,Nf):
    h=w.bond(**kw)
    states=[s for s in itertools.product(range(4),repeat=L) if sum(x>=2 for x in s)==Nc and sum(x in (1,3) for x in s)==Nf]
    idx={s:i for i,s in enumerate(states)}; rr=[];cc=[];vv=[]
    for s,i in idx.items():
        for j in range(L):
            jj=(j+1)%L; col=4*s[j]+s[jj]
            for row in np.nonzero(np.abs(h[:,col])>1e-14)[0]:
                t=list(s); t[j],t[jj]=divmod(row,4); t=tuple(t)
                rr.append(idx[t]);cc.append(i);vv.append(h[row,col])
    H=coo_matrix((vv,(rr,cc)),shape=(len(states),)*2).tocsr()
    e,v=eigsh(H,k=3,which='SA'); o=np.argsort(e); e=e[o]; v=v[:,o]
    # ground may be degenerate (momentum pair): average run statistics over the degenerate space
    deg=np.abs(e-e[0])<1e-8; P=(np.abs(v[:,deg])**2).sum(1)/deg.sum()
    runs=np.array([sum(1 for j in range(L) if s[j]>=2 and s[j-1]<2) for s in states])
    print(kw,L,(Nc,Nf),"E0/L=%.5f"%(e[0]/L),"deg",int(deg.sum()),"P1=%.3f P2=%.3f"%(P[runs==1].sum(),P[runs==2].sum()),flush=True)
for kw in ({},{'V':2.0}):
    run(kw,8,4,2); run(kw,10,4,3)
