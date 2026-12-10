import sys, numpy as np
from jets import admissible
from effective import heff
from classify import table, kind
q=int(sys.argv[1]); L=int(sys.argv[2]); m=4 if q==1 else 3
tests=[('a3',{3:{'a':0.1}}),('b3',{3:{'b':0.1}}),('v4',{4:{'v':0.1}}),('p4',{4:{'p':0.1}}),('a5',{5:{'a':0.1}}),('b5i',{5:{'b':0.1j}})]
for name,ex in tests:
    J,rep=admissible(L,q,ex,fit6=True)
    w,h,A,B,info=heff(L,J,8,check_quadratic=False)
    out={}
    for j,M in enumerate(h):
        T=table(w,M,L)
        out[6+j]={k:np.round(np.mean(a),6) for k,a in T.items() if kind(k,m)=='two_body_exchange'}
        out[f'{6+j}kinds']=sorted(set(kind(k,m) for k in T))
    print(name,'ct6',np.round(rep['ct6'],5),'res6',rep['res6_after_onebody_fit'],'dK6',rep['order6_change_after_fit'])
    print('    ',out)
