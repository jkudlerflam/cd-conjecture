import sys, json, itertools, numpy as np
sys.path.insert(0,'/tmp/audit/sweep12/d4r6')
from uf import comps
from multiprocessing import Pool
D='/home/user/cd-conjecture/contrib/d4_nn_unbounded_20261211/overlap_r6/construction/'
def I(w,L): return int(w.ljust(L,'0'),4)
def check(R,L,S):
    co={};cm={}
    for k in range(4):
        for ms in itertools.combinations_with_replacement(range(4),k):
            if sum(len(S[i]) for i in ms)>L: continue
            for o in set(itertools.permutations(ms)):
                w=''.join(S[i] for i in o);c=R[I(w,L)]
                co.setdefault(c,set()).add(ms);cm.setdefault(ms,set()).add(c)
    return any(len(v)>1 for v in co.values()), any(len(v)>1 for v in cm.values())
def job(h):
    cls,S=h
    rep=np.arange(16)
    for c in cls:
        m=min(int(x,4) for x in c)
        for x in c: rep[int(x,4)]=m
    Rs={(L,p):comps(rep,L,p) for (L,p) in [(12,False),(10,True),(12,True)]}
    out=[]
    for sub in itertools.combinations(S,4):
        r={k:check(R,k[0],sub) for k,R in Rs.items()}
        ok=not any(a or b for a,b in r.values())
        out.append((sub,ok,r))
    return cls,out
if __name__=='__main__':
    d=json.load(open(D+'vh4_A8.json'))
    hs=[(h['classes'],h['S']) for h in d if not h['surviving_4subset'] and all(f['pbc'] and f['L']%2 for f in h['failures'])]
    with Pool(3) as p:
        for cls,out in p.imap(job,hs):
            surv=[s for s,ok,r in out if ok]
            print(cls,'survivors(OBC12,PBC10,PBC12):',surv,flush=True)
