# Invariant for the Gamma=+inf n=3 label chain: steps sigma_i in {+,-} (= c_{i+1}-c_i mod 3); move +++ <-> ---.
# Claim: the cyclically reduced word (delete runs of 3 equal steps cyclically; runs mod 3) is conserved
# (conjugacy class in Z3*Z3) -> frozen pattern of letters + mobile triples.  Check it labels Krylov components.
import numpy as np, sys, itertools, scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
def red(steps):
    s=list(steps)
    changed=True
    while changed and len(s)>=3:
        changed=False
        n=len(s)
        for i in range(n):
            if s[i]==s[(i+1)%n]==s[(i+2)%n] and n>=3:
                idx={i,(i+1)%n,(i+2)%n}; s=[x for k,x in enumerate(s) if k not in idx]; changed=True; break
    # canonical rotation
    if not s: return ()
    rots=[tuple(s[k:]+s[:k]) for k in range(len(s))]
    return min(rots)
L=int(sys.argv[1])
B=[]
for steps in itertools.product((1,2),repeat=L-1):
    c=[0]
    for x in steps: c.append((c[-1]+x)%3)
    if c[-1]!=0 and c.count(0)==c.count(1)==c.count(2):
        for r in range(3): B.append(tuple((x+r)%3 for x in c))
B=sorted(set(B)); idx={b:i for i,b in enumerate(B)}; D=len(B)
rows=[];cols=[]
for i,b in enumerate(B):
    for j in range(L):
        k=(j+1)%L; nb=list(b); nb[j],nb[k]=nb[k],nb[j]
        if all(nb[x]!=nb[(x+1)%L] for x in (j-1,j,k)): rows.append(idx[tuple(nb)]); cols.append(i)
A=sp.csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(D,D))
nc,lab=connected_components(A,directed=False)
inv=[red([ (b[(i+1)%L]-b[i])%3 for i in range(L)]) for b in B]
# invariant constant on components?
bad=0; comp_inv={}
for i in range(D):
    comp_inv.setdefault(lab[i],set()).add(inv[i])
bad=sum(len(v)>1 for v in comp_inv.values())
ninv=len(set(inv))
sizes=np.bincount(lab); big=np.argmax(sizes)
print(f"L={L}: components={nc}, distinct reduced words={ninv}, components with >1 word={bad}; largest component word length={len(next(iter(comp_inv[big])))} (L={L}), triples={ (L-len(next(iter(comp_inv[big]))))//3}")
from collections import Counter
print(" word length histogram over configs:",sorted(Counter(len(x) for x in inv).items()))
