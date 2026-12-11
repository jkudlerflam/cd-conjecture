import sys; import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../qubit_mobile_labels_20261210/exchange_order'))
import numpy as np
from micro import *
L=12
for q in (1,3):
    J=default_jets(q)
    H=microscopic(L,J,4)
    d0=np.asarray(H[0].diagonal()).real; keep=np.flatnonzero(abs(d0)<1e-9)
    S=schur(H,keep); S=S[2:]
    dg=np.asarray(S[0].diagonal()).real
    k2=np.flatnonzero(abs(dg)<1e-9)
    print('q',q,'P',len(keep),'P2',len(k2))
    S2=schur(S,k2)[2:]
    words=keep[k2]
    lead=S2[0]; ld=lead.toarray() if hasattr(lead,'toarray') else lead
    # two-particle states: order-4 diag by separation
    for w_i,w in enumerate(words):
        if bin(w).count('1')==2 and (w&1):
            sep=[j for j in range(1,L) if w>>j&1][0]
            print('  sep',sep,'ord4 diag',round(ld[w_i,w_i].real,6),'offdiag',round(np.abs(ld[w_i]).sum()-abs(ld[w_i,w_i]),6))
