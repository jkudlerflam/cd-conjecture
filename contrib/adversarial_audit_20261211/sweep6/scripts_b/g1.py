import sys, time, numpy as np
sys.path.insert(0,'/tmp/audit/sweep6/b')
from core import *
G={'q3':(3,[(3,1.0,-1,4,[0],[-1,1,2,3,4]),(3,1.0,1,6,[1,2,3,4,5],[6])]),
   'q1':(1,[(3,1.0,-3,2,[0],[-3,1,2]),(3,1.0,1,5,[1,2,5],[4])])}
name=sys.argv[1]; L=int(sys.argv[2]); N=int(sys.argv[3]) if len(sys.argv)>3 else 6
q,js=G[name]; m=4 if q==1 else 3
t=time.time()
H0=Hdefault(L,q,N); a=nested(H0)
H1=[h.copy() for h in H0]
for (k,amp,lo,hi,i,o) in js: H1[k]=(H1[k]+pat(L,amp,lo,hi,i,o)).tocsr()
b=nested(H1)
print(name,'L',L,'dims P,P2,P4',len(a['P']),len(a['P2']),len(a['P4']),'same P2,P4:',np.array_equal(a['P2'],b['P2']),np.array_equal(a['P4'],b['P4']))
print(' parent S1 %.1e K3 %.1e F4 %.1e F5 %.1e'%(a['S1'],a['K3'],abs(a['F'][0]).max(),abs(a['F'][1]).max()))
print(' gadget S1 %.1e K3 %.1e F4 %.1e F5 %.1e'%(b['S1'],b['K3'],abs(b['F'][0]).max(),abs(b['F'][1]).max()))
print(' S change orders 1..5:',['%.1e'%abs(b['S'][k]-a['S'][k]).max() for k in range(1,6)])
print(' K change orders 2..5:',['%.1e'%abs(b['K'][k]-a['K'][k]).max() for k in range(0,4)])
w=a['P4']
print(' parent F6 classes',classify(w,a['F'][2],L,m))
for k in range(2,len(b['F'])):
    D=b['F'][k]-a['F'][k]
    print(' order',k+4,'change classes',classify(w,D,L,m))
np.save('/tmp/audit/sweep6/b/D_%s_L%d.npy'%(name,L),np.array([b['F'][k]-a['F'][k] for k in range(2,len(b['F']))]))
np.save('/tmp/audit/sweep6/b/w_%s_L%d.npy'%(name,L),w)
print('time',time.time()-t)
