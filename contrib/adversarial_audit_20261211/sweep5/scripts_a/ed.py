# independent ED of Theorem G Hamiltonian. bit k of int = qubit k; window content string = qubits i..i+w-1 (wrap)
import sys, itertools, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, json, time
D7=dict(d=7,l=6,nd=3,rd=9,rp=7,W=['000001','010001','011001','100001','101001','110001','111001'])
D8=dict(d=8,l=7,nd=3,rd=10,rp=8,W=['0000001','0010001','0100001','0110001','1000001','1010001','1100001','1110001'])
DS={'d7':D7,'d8':D8}
def code(s): return sum(int(c)<<k for k,c in enumerate(s))   # qubit offset k -> bit k
def winvals(x,i,w,L):
    full=(1<<L)-1
    v=((x>>i)|(x<<(L-i)))&full if i else x
    return v&((1<<w)-1)
def mkbond(kind,d,rng):
    n=d*d
    if kind=='cplx':
        A=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); h=A+A.conj().T
    elif kind=='real':
        A=rng.normal(size=(n,n)); h=A+A.T
    elif kind=='flat':   # h' = -Delta (I - |v><v|): almost all of spectrum at bottom
        v=rng.normal(size=n)+1j*rng.normal(size=n); v/=np.linalg.norm(v); h=-(np.eye(n)-np.outer(v,v.conj()))
    elif kind=='diagneg': # diagonal, all -1 except one pair
        h=-np.eye(n); h[0,0]=0
    elif kind=='proj1':  # h' = -|v><v| rank one (only one negative direction)
        v=rng.normal(size=n)+1j*rng.normal(size=n); v/=np.linalg.norm(v); h=-np.outer(v,v.conj())
    elif kind=='ferro': # h=-sum_a |aa><aa| style, favours equal labels
        h=np.zeros((n,n)); 
        for a in range(d): h[a*d+a,a*d+a]=-1
    elif kind=='swap':
        h=np.zeros((n,n))
        for a in range(d):
            for b in range(d): h[b*d+a,a*d+b]=-1   # -SWAP
    ev=np.linalg.eigvalsh(h); return h-ev[-1]*np.eye(n), ev[-1]-ev[0]
def chainH(hp,d,N,ring):
    dim=d**N; H=np.zeros((dim,dim),complex); hh=hp.reshape(d,d,d,d)
    idx=np.array(list(itertools.product(range(d),repeat=N))); ir=np.arange(dim)
    bonds=[(k,k+1) for k in range(N-1)]+([(N-1,0)] if ring and N>=2 else [])
    if ring and N==2: bonds=[(0,1),(1,0)]
    for (p,q) in bonds:
        for a2 in range(d):
            for b2 in range(d):
                c=hh[a2,b2,idx[:,p],idx[:,q]]; j=idx.copy(); j[:,p]=a2; j[:,q]=b2
                np.add.at(H,(np.ravel_multi_index(j.T,(d,)*N),ir),c)
    return H
def run(name,L,kind,seed,kappas,rp=None,nev=3):
    t0=time.time(); Dz=DS[name]; d,l,nd,rd,W=Dz['d'],Dz['l'],Dz['nd'],Dz['rd'],Dz['W']; rp=rp or Dz['rp']
    rng=np.random.default_rng(seed); hp,Delta=mkbond(kind,d,rng)
    # legal factors of length rp, any phase
    F=set()
    nw=(rp+l-1)//l+1
    for seq in itertools.product(range(d),repeat=nw):
        s=''.join(W[a] for a in seq)
        for p in range(l): F.add(s[p:p+rp])
    flut=np.zeros(1<<rp,bool)
    for f in F: flut[code(f)]=True
    glut=-np.ones(1<<rd,np.int64)
    for a in range(d):
        for b in range(d): glut[code(W[a]+W[b][:nd])]=a*d+b
    n=1<<L; x=np.arange(n,dtype=np.int64)
    P=np.zeros(n,np.int32)
    for j in range(L): P+= ~flut[winvals(x,j,rp,L)]
    # legal strings direct
    legal=set()
    if L%l==0:
        for seq in itertools.product(range(d),repeat=L//l):
            s=''.join(W[a] for a in seq)
            for sh in range(l): legal.add(code(s[sh:]+s[:sh]))
    legal=np.array(sorted(legal),dtype=np.int64)
    zeroP=np.nonzero(P==0)[0]
    assert np.array_equal(zeroP,legal), ('zeroP!=legal',len(zeroP),len(legal))
    illegal=np.nonzero(P>0)[0]; pos=-np.ones(n,np.int64); pos[illegal]=np.arange(len(illegal))
    rows=[];cols=[];vals=[]; leak=0; nfire=np.zeros(n,np.int32)
    datapos=[k for k in range(nd)]+[l+k for k in range(nd)]
    for i in range(L):
        g=glut[winvals(x,i,rd,L)]; st=np.nonzero(g>=0)[0]; ab=g[st]; nfire[st]+=1
        # clear data bits of the window
        mask=0
        for k in datapos: mask|=1<<((i+k)%L)
        base=st & ~mask
        for a2 in range(d):
            for b2 in range(d):
                nb=0; dat=W[a2][:nd]+W[b2][:nd]
                for kk,k in enumerate(datapos):
                    if dat[kk]=='1': nb|=1<<((i+k)%L)
                newst=base|nb; amp=hp[a2*d+b2,ab]
                nz=np.abs(amp)>0
                s_,n_,a_=st[nz],newst[nz],amp[nz]
                pi=pos[s_]; pn=pos[n_]
                leak+=int(np.sum((pi>=0)!=(pn>=0)))
                keep=pi>=0
                rows.append(pn[keep]); cols.append(pi[keep]); vals.append(a_[keep])
    rows=np.concatenate(rows);cols=np.concatenate(cols);vals=np.concatenate(vals)
    Hd=sp.csr_matrix((vals,(rows,cols)),shape=(len(illegal),)*2)
    herm=abs(Hd-Hd.getH()).max() if Hd.nnz else 0
    out=dict(name=name,L=L,rp=rp,kind=kind,seed=seed,Delta=float(Delta),leak=leak,herm=float(herm),n_illegal=int(len(illegal)),nnz=int(Hd.nnz))
    N=L//l
    if L%l==0:
        Er=np.linalg.eigvalsh(chainH(hp,d,N,True))[0]; out['ref']='E0ring'
    else:
        Er=np.linalg.eigvalsh(chainH(hp,d,N,False))[0] if N>=2 else 0.0; out['ref']='Eopen'
    out['Eref']=float(Er)
    Pi=P[illegal].astype(float)
    res={}
    from scipy.sparse.csgraph import connected_components
    nc,lab=connected_components(Hd,directed=False)
    order=np.argsort(lab,kind='stable'); counts=np.bincount(lab); starts=np.concatenate([[0],np.cumsum(counts)])
    out['ncomp']=int(nc); out['maxcomp']=int(counts.max())
    Hcsr=Hd.tocsr(); offabs=np.asarray(abs(Hcsr).sum(axis=1)).ravel()-np.abs(Hcsr.diagonal())
    for kap in kappas:
        Lam=kap*Delta; diag=Hcsr.diagonal().real+Lam*Pi
        gers=diag-offabs
        cmin=np.full(nc,np.inf); np.minimum.at(cmin,lab,gers)
        db=Lam*Pi-Delta*nfire[illegal]; cmin2=np.full(nc,np.inf); np.minimum.at(cmin2,lab,db)
        cmin=np.maximum(cmin,cmin2)
        best=np.inf; nd_=0
        for c in np.argsort(cmin):
            if cmin[c]>=best: break
            idx=order[starts[c]:starts[c+1]]
            if len(idx)<=2500:
                sub=Hcsr[idx][:,idx].toarray()+np.diag(Lam*Pi[idx]); e=np.linalg.eigvalsh(sub)[0]
            else:
                sub=Hcsr[idx][:,idx]+sp.diags(Lam*Pi[idx])
                e=sla.eigsh(sub,k=1,which='SA',tol=1e-9,ncv=40,maxiter=20000,return_eigenvectors=False)[0]
                assert e<=sub.diagonal().real.min()+1e-9
            nd_+=1
            best=min(best,e)
        res[kap]=dict(margin=float((best-Er)/Delta),proofK=float(kap-4),ndiag=nd_)
    out['res']=res; out['t']=time.time()-t0
    print(json.dumps(out),flush=True)
if __name__=='__main__':
    name,L,kind,seed=sys.argv[1],int(sys.argv[2]),sys.argv[3],int(sys.argv[4]); kap=[float(k) for k in sys.argv[5].split(',')]
    rp=int(sys.argv[6]) if len(sys.argv)>6 else None
    run(name,L,kind,seed,kap,rp)
