import numpy as np, sys, json, time
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
sys.path.insert(0,'/tmp/audit/sweep3/c')
import ed
def sector(L,sp4):
    # enumerate base-4 states with sum m =0 (and sp4 charge 0) via iterative build
    states=np.zeros(1,dtype=np.int64); tw=np.zeros(1,int); q=np.zeros(1,int)
    two=np.array([3,1,-1,-3]); qq=np.array([1,0,0,-1])
    for site in range(L):
        states=(states[:,None]*4+np.arange(4)[None,:]).ravel()
        tw=(tw[:,None]+two[None,:]).ravel(); q=(q[:,None]+qq[None,:]).ravel()
        rem=L-site-1
        ok=np.abs(tw)<=3*rem
        if sp4: ok&=np.abs(q)<=rem
        states,tw,q=states[ok],tw[ok],q[ok]
    ok=(tw==0)&((q==0) if sp4 else True)
    return np.sort(states[ok])
def build(h,L,sp4):
    st=sector(L,sp4); D=len(st)
    rows=[];cols=[];vals=[]
    for i in range(L):
        j=(i+1)%L
        pi=4**(L-1-i); pj=4**(L-1-j)
        a=(st//pi)%4; b=(st//pj)%4
        for x in range(4):
          for y in range(4):
            sel=np.nonzero((a==x)&(b==y))[0]
            if len(sel)==0: continue
            for u in range(4):
              for w in range(4):
                val=h[u*4+w,x*4+y]
                if abs(val)<1e-13: continue
                new=st[sel]+(u-x)*pi+(w-y)*pj
                idx=np.searchsorted(st,new)
                rows.append(idx);cols.append(sel);vals.append(np.full(len(sel),val))
    H=sp.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(D,D))
    return st,H
def ent(st,psi,L,ell):
    full=np.zeros(4**L); full[st]=psi
    M=full.reshape(4**ell,-1); s=np.linalg.svd(M,compute_uv=False)**2; s=s[s>1e-14]
    return float(-(s*np.log(s)).sum())
if __name__=='__main__':
    tag=sys.argv[1]; L=int(sys.argv[2]); P=ed.P
    sp4=False
    if tag.startswith('sp4'):
        phi=float(tag[3:])*np.pi; h=-(np.cos(phi)*P[0]+np.sin(phi)*P[2]); sp4=True
    else:
        lam={'p4top':[0,-0.382,-0.830,-0.406],'p4b':[0,-0.077,-0.945,-0.317],'su4':[-1,1,-1,1]}[tag]
        h=ed.bond_lam(lam)
    t=time.time(); st,H=build(h,L,sp4); tb=time.time()-t
    w,V=eigsh(H,k=4,which='SA',tol=1e-10)
    o=np.argsort(w); w=w[o]; V=V[:,o]
    Ss=[ent(st,V[:,0],L,l) for l in range(1,L//2+1)] if L<=12 else None
    print(json.dumps(dict(tag=tag,L=L,D=len(st),E=w.tolist(),S=Ss,tb=tb,t=time.time()-t)),flush=True)
