"""What do admissible low-order jets change in K6 (after one-body compensation)?"""
import sys, numpy as np
from jets import admissible
from micro import staged, default_jets
from classify import table, kind, bits, mi
from fractions import Fraction
q=int(sys.argv[1]); L=int(sys.argv[2]); m=4 if q==1 else 3
d6=staged(L,default_jets(q),6); P4=d6['P4']; K0=d6['F'][2]
nn=np.array([bin(int(s)).count('1') for s in P4])
for name,ex in [('v1',{1:{'v':1.}}),('v2',{2:{'v':1.}}),('a2',{2:{'a':1.}}),('a2i',{2:{'a':1j}}),('b2',{2:{'b':1.}}),('p3',{3:{'p':1.}}),('p3i',{3:{'p':1j}})]:
    for lam in (0.1,0.2):
        exl={k:{kk:vv*lam for kk,vv in d.items()} for k,d in ex.items()}
        try:
            J,rep=admissible(L,q,exl,fit6=True)
        except AssertionError as e:
            print(name,lam,'inadmissible',e);continue
        if not rep.get('ok'): print(name,lam,'not ok',rep);continue
        K=staged(L,J,6)['F'][2]; D=K-K0
        T=table(P4,D,L)
        diag={k[0]:np.round(np.mean(a).real,6) for k,a in T.items() if kind(k,m)=='diagonal'}
        other={k:np.round(np.mean(a),6) for k,a in T.items() if kind(k,m)!='diagonal'}
        nch=float(max(np.abs(D[np.ix_(nn==a,nn==b)]).max(initial=0) for a in range(4) for b in range(4) if a!=b and (nn==a).any() and (nn==b).any()))
        print(name,lam,'N2 diag change by gap',dict(sorted(diag.items())),'| other N2',other,'| N-changing',round(nch,6))
