import numpy as np, sys, itertools
from fractions import Fraction
import sympy as sp
import json
cls=json.loads(sys.argv[2]) if len(sys.argv)>2 else [('02','10','31'),('11','22'),('13','20')]
def vec(w,off):
    v=[0]*8
    for i,c in enumerate(w): v[int(c)*2+(i+off)%2]+=1
    return v
rel=[]
for c in cls:
    for a,b in itertools.combinations(c,2):
        for off in (0,1):
            rel.append([x-y for x,y in zip(vec(a,off),vec(b,off))])
e0=[[1 if k==2*0+p else 0 for k in range(8)] for p in (0,1)]
base=sp.Matrix(rel+e0)
r0=base.rank()
S=sys.argv[1].split(',')
V=[vec(w,0) for w in S]
print('period-2 rank of labels mod relations+vacuum:', sp.Matrix(rel+e0+V).rank()-r0)
# conserved charges: nullspace of rel (as functionals)
ns=sp.Matrix(rel).nullspace()
print('number of period-2 charges incl vacuum', len(ns))
for n in ns: print(list(n.T), [ (sp.Matrix([V[i]])*n)[0] for i in range(len(S))])
Q=sp.Matrix(ns).reshape(len(ns),8) if False else sp.Matrix.hstack(*ns).T  # charges x 8
def ch(ms):
    v=sp.zeros(8,1)
    for i in ms: v+=sp.Matrix(V[i])
    return Q*v
# ignore vacuum: project out vacuum components -> compare charges after subtracting vacuum part: use quotient check via rank
found=[]
for k in range(1,6):
  for k2 in range(1,6):
    for a in itertools.combinations_with_replacement(range(4),k):
      for b in itertools.combinations_with_replacement(range(4),k2):
        if a>=b and k==k2: continue
        if set(a)&set(b): continue
        d=sp.zeros(8,1)
        for i in a: d+=sp.Matrix(V[i])
        for i in b: d-=sp.Matrix(V[i])
        if sp.Matrix(rel+e0+[list(d)]).rank()==r0:
            found.append((a,b))
    if found: break
  if found: break
print('smallest abelian relations', [( [S[i] for i in a],[S[i] for i in b]) for a,b in found[:10]])
