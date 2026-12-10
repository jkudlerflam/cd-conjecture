"""Check of the classical lemma in NN.md: for a diagonal nearest-neighbour qubit bond
e(s,t) plus field, ring energies depend only on (N1, N11); the ground degeneracy grows
exponentially with L only on the faces 'no 11' (a=0,b>0) or 'no 00' (its spin flip), or
for the zero bond. Brute force over rings L=6..16 for random and face-tuned bonds."""
import numpy as np, itertools, json
rng=np.random.default_rng(7)
def degeneracy(e, L):
    best=None; cnt=0
    for s in range(2**L):
        b=[(s>>k)&1 for k in range(L)]
        E=sum(e[b[k]][b[(k+1)%L]] for k in range(L))
        if best is None or E<best-1e-12: best,cnt=E,1
        elif abs(E-best)<1e-12: cnt+=1
    return cnt
cases={'random':lambda: rng.normal(size=(2,2)),
       'no-11 face (a=0,b>0)':lambda: np.array([[0,0],[0,1.0]]),
       'no-00 face':lambda: np.array([[1.0,0],[0,0]]),
       'domain walls cost (edge N1=N11)':lambda: np.array([[0,1.0],[1.0,0]]),
       'Neel vertex (equal neighbours cost)':lambda: np.array([[1.0,0],[0,1.0]])}
out={}
for name,f in cases.items():
    e=f(); out[name]=[degeneracy(e,L) for L in range(6,17)]
    print(name, out[name])
json.dump(out,open('classical_faces.json','w'))
