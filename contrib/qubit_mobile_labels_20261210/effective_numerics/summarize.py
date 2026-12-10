import sys, json, numpy as np
d=json.load(open(sys.argv[1])); m=d['m']
data=d['data']
Ls=sorted(set(x['L'] for x in data)); Js=sorted(set(x['J'] for x in data))
for J in Js:
    print('J=',J)
    for L in Ls:
        rows=[x for x in data if x['L']==L and x['J']==J]
        levels=sorted((e,tuple(x['comp']),x['k']) for x in rows for e in x['E'])
        E0,c0,k0=levels[0]
        gs=[l for l in levels if l[1]==c0]
        # lowest other-composition level
        oc=min(l for l in levels if l[1]!=c0) if any(l[1]!=c0 for l in levels) else None
        same_k0=[l for l in gs if l[2]==k0]
        exc_same=[l for l in gs if not (l[2]==k0 and l is same_k0[0])]
        print(f'  L={L} E0={E0:.4f} comp={c0} k={k0} | next same comp: {exc_same[0][0]-E0:.4f} (k={exc_same[0][2]}) | other comp: {oc[0]-E0:.4f} {oc[1]} k={oc[2]}')
