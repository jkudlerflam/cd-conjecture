import sys, itertools, numpy as np
sys.path.insert(0,'/tmp/audit/sweep12/d4r6')
from uf import comps
from all4sets import triple, I
rep=np.array([0, 1, 2, 3, 4, 5, 6, 7, 2, 9, 5, 11, 12, 13, 14, 15]) # placeholder
import json
cls=json.loads(sys.argv[2]) if len(sys.argv)>2 else [('02','10','31'),('11','22'),('13','20')]
rep=np.arange(16)
for c in cls:
    m=min(int(x,4) for x in c)
    for x in c: rep[int(x,4)]=m
S=sys.argv[1].split(',')
for L,p in [(10,True),(11,True),(12,True),(12,False),(13,False)]:
    if 3*4>L: 
        pass
    R=comps(rep,L,p)
    co={};cm={}
    for k in range(4):
        for ms in itertools.combinations_with_replacement(range(4),k):
            if sum(len(S[i]) for i in ms)>L: continue
            for o in set(itertools.permutations(ms)):
                w=''.join(S[i] for i in o); c=R[I(w,L)]
                co.setdefault(c,set()).add(ms);cm.setdefault(ms,set()).add(c)
    print(L,'pbc' if p else 'obc','merged',[sorted(v) for v in co.values() if len(v)>1][:4],'notpass',[m for m,v in cm.items() if len(v)>1][:4],flush=True)
    del R
