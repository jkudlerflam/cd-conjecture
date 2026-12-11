"""Full ED check: odd-in-eps part of the low (P4) manifold spectrum vs prediction from Schur h6+eps*h7."""
import sys, numpy as np
sys.path.insert(0,'/tmp/audit/sweep6/b')
from core import *

name=sys.argv[1]; L=int(sys.argv[2]); eps_list=[float(x) for x in sys.argv[3].split(',')]
q,js=G[name]; N=7
H=Hdefault(L,q,N)
for (k,amp,lo,hi,i,o) in js: H[k]=(H[k]+pat(L,amp,lo,hi,i,o)).tocsr()
b=nested(H); n4=len(b['P4'])
h6=b['F'][2]; h7=b['F'][3]
Hd=[h.toarray() for h in H]
for eps in eps_list:
    ev={}
    for sg in (1,-1):
        e=sg*eps
        M=sum(e**k*Hd[k] for k in range(N+1))
        w=np.linalg.eigvalsh(M)
        low=np.sort(w[np.argsort(abs(w))[:n4]]); nxt=np.sort(abs(w))[n4]
        ev[sg]=low
    odd=(ev[1]-ev[-1])/2/eps**7; even=(ev[1]+ev[-1])/2/eps**6
    pp=np.linalg.eigvalsh(h6+eps*h7); pm=np.linalg.eigvalsh(h6-eps*h7)
    podd=(pp-pm)/2/eps
    print('eps',eps,'n4',n4,'next |E|/eps^4 %.3f'%(nxt/eps**4),'max|E_low|/eps^6 %.2f'%abs(ev[1]).max()/1 if False else '')
    print('  even part/eps^6 vs eig h6: maxdiff %.3e (max %.1f)'%(abs(even-np.linalg.eigvalsh(h6)).max(),abs(even).max()))
    print('  ED odd part/eps^7: max %.4f ; Schur-predicted odd/eps^7 max %.4f ; maxdiff %.3e'%(abs(odd).max(),abs(podd).max(),abs(odd-podd).max()))
