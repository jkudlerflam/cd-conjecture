"""Attack on nogo A3 '84 non-trivial laws include every abelian conservation law'.
Enumerate allowed-replacement sets M[(a,b),(c,e)] for
 (U)  uniform integer charges   q(a)+q(b) == q(c)+q(e)
 (ZN) uniform Z_N charges       q(a)+q(b) == q(c)+q(e) mod N
 (S)  staggered charges         q(a)-q(b) == q(c)-q(e)   (sum_i (-1)^i q(s_i), well defined on even rings)
and intersections. Report how many Z_N / staggered sets are NOT among the uniform-U(1) sets."""
import itertools, numpy as np, json
R=range(4)
def law(f):
    M=np.zeros((16,16),bool)
    for a,b,c,e in itertools.product(R,repeat=4): M[a*4+b,c*4+e]=f(a,b,c,e)
    return M.tobytes()
U=set()
for q in itertools.product(range(-6,7),repeat=4):
    U.add(law(lambda a,b,c,e:q[a]+q[b]==q[c]+q[e]))
full=np.ones((16,16),bool).tobytes()
U.discard(full)
print("uniform U(1) laws (non-trivial):",len(U))
Z=set()
for N in range(2,13):
    for q in itertools.product(range(N),repeat=4):
        Z.add(law(lambda a,b,c,e:(q[a]+q[b]-q[c]-q[e])%N==0))
Z.discard(full)
print("Z_N laws (N<=12):",len(Z),"of which not uniform-U(1):",len(Z-U))
S=set()
for q in itertools.product(range(-6,7),repeat=4):
    S.add(law(lambda a,b,c,e:q[a]-q[b]==q[c]-q[e]))
S.discard(full)
print("staggered laws:",len(S),"of which not uniform:",len(S-U))
# pair-flip (TL) moves aa->bb allowed by every staggered law; check one: generic staggered q
q=(0,1,3,7); M=np.frombuffer(law(lambda a,b,c,e:q[a]-q[b]==q[c]-q[e]),bool).reshape(16,16)
print("generic staggered law allows aa->bb:",all(M[a*5,b*5] for a in R for b in R))
# reflection orbit count of faces (S4 x reversal)
from scipy.sparse.csgraph import connected_components
E=[(a,b) for a in R for b in R]
def A_of(m):
    A=np.zeros((4,4),int)
    for k,(a,b) in enumerate(E):
        if m>>k&1:A[a,b]=1
    return A
good=[m for m in range(1,1<<16) if (lambda A:(lambda n_l:all(n_l[1][a]==n_l[1][b] for a,b in zip(*np.nonzero(A))))(connected_components(A,directed=True,connection='strong')))(A_of(m))]
def act(p,m,rev):
    r=0
    for k,(a,b) in enumerate(E):
        if m>>k&1:
            x,y=(p[b],p[a]) if rev else (p[a],p[b]); r|=1<<(x*4+y)
    return r
seen=set();orb=0
for m in good:
    if m in seen: continue
    orb+=1
    for p in itertools.permutations(R):
        for rev in (0,1): seen.add(act(p,m,rev))
print("face orbits under S4 x reflection:",orb)
json.dump(dict(uniform=len(U),ZN_new=len(Z-U),stag=len(S),stag_new=len(S-U),orbits_refl=orb),open('laws_check.json','w'))
