# frustration-free kernel dims of sum_i P_{i,i+1} on rings, d=4, generic rank-r projectors (non-diagonal)
import numpy as np, scipy.sparse as sp
rng=np.random.default_rng(0); d=4
def ring_H(P,L):
    H=sp.csr_matrix((d**L,d**L))
    for i in range(L-1):
        H=H+sp.kron(sp.kron(sp.identity(d**i),sp.csr_matrix(P)),sp.identity(d**(L-i-2)))
    # closing bond: permute
    Pm=P.reshape(d,d,d,d)
    import itertools
    # build closing bond acting on sites L-1,0 via dense permutation for small L
    dim=d**L; idx=np.arange(dim); digs=[(idx//d**(L-1-q))%d for q in range(L)]
    rows=[];cols=[];vals=[]
    for a in range(d):
      for b in range(d):
        for a2 in range(d):
          for b2 in range(d):
            v=Pm[a2,b2,a,b]  # <a2 b2|P|a b> with site L-1 first
            if abs(v)<1e-14: continue
            m=(digs[L-1]==a)&(digs[0]==b)
            src=idx[m]; dst=src+(a2-a)*1+(b2-b)*d**(L-1)
            rows+=list(dst);cols+=list(src);vals+=[v]*len(src)
    H=H+sp.csr_matrix((vals,(rows,cols)),shape=(dim,dim))
    return H
for r in [1,2,3,4,5]:
    Q,_=np.linalg.qr(rng.normal(size=(16,r))+1j*rng.normal(size=(16,r)))
    P=Q@Q.conj().T
    out=[]
    for L in [3,4,5]:
        e=np.linalg.eigvalsh(ring_H(P,L).toarray())
        out.append(int((np.abs(e)<1e-8).sum()))
    print('rank',r,'kernel dims L=3..5',out, flush=True)
