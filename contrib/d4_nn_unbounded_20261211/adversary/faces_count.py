"""Independent count of classical d=4 NN faces = nonempty digraphs on 4 vertices (loops allowed) in which every
edge lies inside a strongly connected component (scipy SCC, different method from nogo/faces4.py).
Also: S4 orbit count via Burnside, and spectral radii set; brute-force witness check at L=5,6 on random sample."""
import itertools, numpy as np, json
from scipy.sparse.csgraph import connected_components
D=4; E=[(a,b) for a in range(D) for b in range(D)]
def A_of(m):
    A=np.zeros((D,D),int)
    for k,(a,b) in enumerate(E):
        if m>>k&1: A[a,b]=1
    return A
good=[]
for m in range(1,1<<16):
    A=A_of(m); n,lab=connected_components(A,directed=True,connection='strong')
    if all(lab[a]==lab[b] for k,(a,b) in enumerate(E) if m>>k&1): good.append(m)
perms=list(itertools.permutations(range(D)))
def act(p,m):
    r=0
    for k,(a,b) in enumerate(E):
        if m>>k&1: r|=1<<(p[a]*D+p[b])
    return r
gs=set(good)
# Burnside: orbits = (1/24) sum_p fix(p)
fix=sum(sum(1 for m in good if act(p,m)==m) for p in perms)
print("labelled",len(good),"orbits(Burnside)",fix/24)
rhos=sorted({round(max(abs(np.linalg.eigvals(A_of(m)))),4) for m in good})
print("n distinct rho",len(rhos),"max",rhos[-1])
# brute-force witness: ground states of E=1-1_H at L=6 equal closed walks
rng=np.random.default_rng(1); bad=0
for m in rng.choice(good,300):
    A=A_of(m); W=1-A
    for L in (5,6):
        cnt=np.trace(np.linalg.matrix_power(A,L))
        if cnt==0: continue
        en=[sum(W[s[i],s[(i+1)%L]] for i in range(L)) for s in itertools.product(range(D),repeat=L)]
        if not(min(en)==0 and en.count(0)==cnt): bad+=1
print("witness failures",bad)
json.dump(dict(labelled=len(good),orbits=fix/24,n_rho=len(rhos)),open("faces_count.json","w"))
