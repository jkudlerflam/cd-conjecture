"""Sector ground energies (per residue content) of the leading ladder model. Units of t_m.
usage: sectors.py q L N 'json pars (units of t)' [k]"""
import sys, json, time
from effmodel_contacts import *
q=int(sys.argv[1]); L=int(sys.argv[2]); N=int(sys.argv[3]); pars=json.loads(sys.argv[4])
m=LD.parameters(q)['m']; t=LD.parameters(q)['t']
p={k:v*t for k,v in pars.items()}
legs=legdata(L,q,N); res={}
for c in cyclic_reps(N,m):
    B,H=build(L,q,c,p,legs)
    if len(B)==0: continue
    res[c]=(lowest(H)[0]/t+N*pars.get('tau',0),len(B))
s=sorted(res.items(),key=lambda kv:kv[1][0])
print(L,N,pars,' '.join(f'{"".join(map(str,c))}:{e:+.4f}' for c,(e,d) in s),'| dims',max(d for e,d in res.values()),flush=True)
