import sys, numpy as np
sys.path.insert(0,'/tmp/audit/sweep6/b')
from core import occ, label_class
name=sys.argv[1]; L=int(sys.argv[2]); m=4 if name=='q1' else 3
D=np.load('/tmp/audit/sweep6/b/D_%s_L%d.npy'%(name,L)); w=np.load('/tmp/audit/sweep6/b/w_%s_L%d.npy'%(name,L))
ix={int(s):i for i,s in enumerate(w)}
for k,Dk in enumerate(D):
    o=k+6; print('=== order',o)
    # N0->N1 creation, N=1 hops
    if 1 in ix: print(' N0->N1 (create at 0):',np.round(Dk[ix[1],ix[0]],6),' N1 diag',np.round(Dk[ix[1],ix[1]],6))
    print(' N=1 hops 0->r:',{r:np.round(Dk[ix[1<<r],ix[1]],5) for r in range(1,L) if abs(Dk[ix[1<<r],ix[1]])>1e-9})
    print(' N1->N2 from {0}:',{tuple(occ(int(s),L)):np.round(Dk[i,ix[1]],4) for s,i in ix.items() if bin(s).count('1')==2 and abs(Dk[i,ix[1]])>1e-9})
    # two-body: from {0,g}
    for g in range(3,L//2+1):
        s0=1|(1<<g)
        if s0 not in ix: continue
        row={tuple(occ(int(s),L)):(np.round(Dk[i,ix[s0]],4),label_class(int(s),s0,L,m)) for s,i in ix.items() if bin(s).count('1')==2 and abs(Dk[i,ix[s0]])>1e-9 and s!=s0}
        print(' N2 from {0,%d}:'%g,row)
