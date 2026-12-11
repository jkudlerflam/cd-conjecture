import sys; sys.path.insert(0,'/tmp/audit/order4')
from eff4 import *
L=int(sys.argv[1])
for q in (1,3):
    H=Hs(L,jets(q),4); res={}
    for eps in (2e-2,1e-2):
        M=sum(eps**k*H[k] for k in range(5)).toarray()
        w=np.linalg.eigvalsh(M)/eps**4
        res[eps]=np.sort(w[w<50])
    a,b=res[2e-2],res[1e-2]
    print('q',q,'count low',len(a),len(b))
    ext=2*b-a
    vals,cnt=np.unique(np.round(ext,2),return_counts=True); print('  Richardson eigen/eps^4:',dict(zip(vals,cnt)))
