import sys, json, glob, itertools, numpy as np, time
sys.path.insert(0,'/tmp/audit/sweep12/d4r6')
from uf import comps
D='/home/user/cd-conjecture/contrib/d4_nn_unbounded_20261211/overlap_r6/construction/'
def w4(x): return np.base_repr(x,4).zfill(4)
def I(w,L): return int(w.ljust(L,'0'),4)
def pairlevel(rep, roomy):
    R4=comps(rep,4,False); R6=comps(rep,6,False)
    Lm=7 if roomy else 6
    Rm=R6 if not roomy else comps(rep,7,False)
    cand=[];seen=set()
    for x in range(1,256):
        w=w4(x)
        if R4[x]==R4[0]: continue
        if Rm[I(w,Lm)]!=Rm[I('00'+w,Lm)]: continue
        key=R6[I(w,6)] if not roomy else Rm[I(w,Lm)]
        if key in seen: continue
        seen.add(key);cand.append(w)
    Lp=10 if roomy else 9
    R=comps(rep,Lp,False); emp=R[0]
    single={u:R[I(u,Lp)] for u in cand}
    pair={(u,v):R[I(u+v,Lp)] for u in cand for v in cand}
    atomic={u: all(single[u]!=pair[x,y] for x in cand for y in cand) for u in cand}
    ok=[u for u in cand if single[u]!=emp and pair[u,u]!=emp and pair[u,u]!=single[u]]
    sets=[]
    for S in itertools.combinations(ok,4):
        if any(pair[u,v]!=pair[v,u] for u,v in itertools.combinations(S,2)): continue
        vals=[emp]+[single[u] for u in S]+[pair[u,v] for u,v in itertools.combinations_with_replacement(S,2)]
        if len(set(vals))!=len(vals): continue
        sets.append((S, all(atomic[u] for u in S)))
    return cand, sets
def triple(Rs,S):
    res={}
    for (L,pbc),R in Rs.items():
        co={};cm={}
        for k in range(4):
            for ms in itertools.combinations_with_replacement(range(4),k):
                for o in set(itertools.permutations(ms)):
                    w=''.join(S[i] for i in o)
                    c=R[I(w,L)];co.setdefault(c,set()).add(ms);cm.setdefault(ms,set()).add(c)
        res[(L,pbc)]=(any(len(v)>1 for v in co.values()), any(len(v)>1 for v in cm.values()))
    return res
if __name__=='__main__':
    roomy = sys.argv[2]=='roomy'
    files=sorted(glob.glob(D+sys.argv[1]))
    tot=0;surv_full=[];surv_obc=[]
    for f in files:
        for h in json.load(open(f))['hits']:
            rep=np.array(h['rep'],np.int64)
            reported=[w4(x) for x in h['S'] if x]
            cand,sets=pairlevel(rep,roomy)
            Rs={(L,p):comps(rep,L,p) for L in (12,) for p in (False,True)}
            ns=0
            for S,at in sets:
                tot+=1;ns+=1
                r=triple(Rs,S)
                obcbad=r[(12,False)][0]
                anybad=any(a or b for a,b in r.values())
                if not anybad: surv_full.append((h['rep'],S,at))
                if not obcbad: surv_obc.append((h['rep'],S,at,r))
            print(f.split('/')[-1],'reported',reported,'all pair-level 4-sets',len(sets),flush=True)
    print('total 4-sets',tot,'survive all (L=11 OBC+PBC, merge+passing):',len(surv_full))
    for s in surv_full: print('  FULL',s)
    print('survive OBC-merge only:',len(surv_obc))
    for s in surv_obc[:40]: print('  OBC',s[1],s[2],{k:v for k,v in s[3].items()})
