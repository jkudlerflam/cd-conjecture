"""Independent first-order Krylov sector counter on classical d=4 faces, for laws beyond uniform U(1):
Z_N and staggered (sublattice) charges. Faces: full face (zero bond), H_inc, 3-species blockade.
Moves: any adjacent-pair replacement (a,b)->(c,e) allowed by the law, staying in the ground set (closed H-walks)."""
import itertools, numpy as np, sys
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
R=range(4)
def face(edges):
    A=np.zeros((4,4),int)
    for a,b in edges: A[a,b]=1
    return A
H_inc=face([(0,0)]+[(0,x) for x in (1,2,3)]+[(x,0) for x in (1,2,3)]+[(1,2),(1,3),(2,3)])
blockade=face([(0,0)]+[(0,x) for x in (1,2,3)]+[(x,0) for x in (1,2,3)])
full=np.ones((4,4),int)
def ground(A,L):
    out=[s for s in itertools.product(R,repeat=L) if all(A[s[i],s[(i+1)%L]] for i in range(L))]
    return out
def sectors(A,L,allowed):
    G=ground(A,L); idx={s:i for i,s in enumerate(G)}; r=[];c=[]
    for s,i in idx.items():
        for j in range(L):
            jj=(j+1)%L; a,b=s[j],s[jj]
            for x,y in itertools.product(R,repeat=2):
                if (x,y)!=(a,b) and allowed(a,b,x,y,j):
                    t=list(s); t[j]=x; t[jj]=y; t=tuple(t)
                    if t in idx: r.append(i); c.append(idx[t])
    n=len(G); M=coo_matrix((np.ones(len(r)),(r,c)),shape=(n,n))
    k,lab=connected_components(M,directed=False)
    sizes=np.bincount(lab); return len(G),k,int((sizes==1).sum())
laws={
 'generic':lambda a,b,x,y,j:True,
 'Z2 q=(0,1,1,1)':lambda a,b,x,y,j:(int(a>0)+int(b>0)-int(x>0)-int(y>0))%2==0,
 'Z3 q=(0,0,1,2)':lambda a,b,x,y,j:([0,0,1,2][a]+[0,0,1,2][b]-[0,0,1,2][x]-[0,0,1,2][y])%3==0,
 'Z4 q=(0,1,2,3)':lambda a,b,x,y,j:(a+b-x-y)%4==0,
 'stag q=(0,1,3,7)':lambda a,b,x,y,j:[0,1,3,7][a]-[0,1,3,7][b]==[0,1,3,7][x]-[0,1,3,7][y],
 'stag q=(0,1,2,3)':lambda a,b,x,y,j:a-b==x-y,
 'U1 q=(0,1,3,7)':lambda a,b,x,y,j:[0,1,3,7][a]+[0,1,3,7][b]==[0,1,3,7][x]+[0,1,3,7][y],
}
for L in (6,8):
    for fname,A in (('full',full),('H_inc',H_inc),('blockade',blockade)):
        if fname=='full' and L>8: continue
        for ln,f in laws.items():
            n,k,fr=sectors(A,L,f)
            print(f"L={L} {fname:9s} {ln:18s} ground={n:6d} sectors={k:6d} frozen={fr}",flush=True)
