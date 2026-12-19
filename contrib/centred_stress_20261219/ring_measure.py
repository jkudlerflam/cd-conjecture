"""Flux-free finite stress response for the four-term periodic qubit bond."""
import os
for key in ("OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OMP_NUM_THREADS",
            "MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[key]="1"
import argparse
import csv
from pathlib import Path
import sys
from time import perf_counter
import numpy as np
from scipy.sparse.linalg import eigsh,cg,LinearOperator
from scipy.linalg import eigh

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"d2_xy_yx_chirality_imps_20261118/scripts/ring"))
import ring_ed as R
DELTA=3/16
FIELDS=(1.772,1.783)


def modes(bonds,ids,psi,mt,out,n,h):
    """Return interaction (bond-centred) and field (site-centred) columns."""
    o=bonds.orb
    L=o.L
    q=2*np.pi*n/L
    ph=np.exp(2j*np.pi*mt*np.arange(L)/L)
    x=o.rep[ids]
    index=np.full(len(o.rep),-1,int)
    index[out]=np.arange(len(out))
    take=np.searchsorted(bonds.ids,ids)
    assert np.array_equal(bonds.ids[take],ids)
    V=np.zeros((len(out),2),complex)
    edge=np.zeros(len(ids),complex)
    field=edge.copy()
    for j in range(L):
        z=1-2*((x>>j)&1)
        y=1-2*((x>>((j+1)%L))&1)
        phase=np.exp(1j*q*(j+.5))
        edge+=phase*z*y
        field-=h*np.exp(1j*q*j)*z
        dest=index[bonds.dst[j,take]]
        live=dest>=0
        flip=1j*phase*ph[bonds.shift[j,take]]*bonds.amp[j,take]*psi
        np.add.at(V[:,0],dest[live],flip[live])
    dest=index[ids]
    live=dest>=0
    V[dest[live],0]+=edge[live]*psi[live]
    V[dest[live],1]=field[live]*psi[live]
    return V


def low(H,count):
    size=H.shape[0]
    if size<=260 or count+2>=size:
        return eigh(H.toarray())
    v=np.random.standard_normal(size)+1j*np.random.standard_normal(size)
    E,U=eigsh(H,k=count,which="SA",tol=2.e-12,v0=v)
    # Complex ARPACK can return nonorthogonal vectors in exact degeneracies.
    Q=np.linalg.qr(U)[0]
    E,W=eigh(Q.conj().T@(H@Q))
    U=Q@W
    err=np.linalg.norm(H@U-U*E,axis=0).max()
    assert err<1.e-8,err
    return E,U


def measure(H,E0,V,count):
    E,U=low(H,count)
    gaps=E-E0
    assert gaps.min()>-1.e-8
    keep=gaps>1.e-8
    amp=U.conj().T@V
    pieces=amp[keep]/gaps[keep,None]
    small=gaps[keep]
    proj=U@amp
    W=U[:,keep]@pieces
    err=0.
    if len(E)<H.shape[0]:
        # Deflate the full low block, including any zero levels.
        def mv(x):
            return H@x-E0*x+U@((1.-gaps)*(U.conj().T@x))
        A=LinearOperator(H.shape,matvec=mv,dtype=complex)
        for i in range(V.shape[1]):
            b=V[:,i]-proj[:,i]
            x,flag=cg(A,b,atol=2.e-12,rtol=5.e-12,maxiter=3500)
            assert flag==0
            W[:,i]+=x-U@(U.conj().T@x)
    res=H@W-E0*W-V+U[:,~keep]@amp[~keep]
    err=np.linalg.norm(res)
    assert err<1.e-8
    boundary=np.inf if len(E)==H.shape[0] else gaps[-1]
    return small,pieces,W,err,boundary


def ground(orb,h):
    spec=[]
    for p in (0,1):
        b=R.Bonds(orb,p,DELTA,h)
        for m in range(orb.L):
            H,_=b.block(m)
            if H.shape[0]:
                e,U=low(H,1)
                spec.append((e[0],p,m))
    spec.sort()
    return spec[0][0],[(p,m) for e,p,m in spec if e<spec[0][0]+1.e-8]


def report(L,h,count,ms,save):
    start=perf_counter()
    orb=R.Orbits(L)
    E0,labels=ground(orb,h)
    print(L,h,"ground",E0,labels,"elapsed",round(perf_counter()-start,2),flush=True)
    result=[]
    for p,m in labels:
        b=R.Bonds(orb,p,DELTA,h)
        H,ids=b.block(m)
        e,U=low(H,3)
        assert abs(e[0]-E0)<1.e-8 and (len(e)==1 or e[1]-E0>1.e-8)
        psi=U[:,0]
        for n in ms:
            mt=(m-n)%L
            H,out=b.block(mt)
            V=modes(b,ids,psi,mt,out,n,h)
            gaps,parts,W,err,edge=measure(H,E0,V,count)
            q=2*np.pi*abs(n)/L
            for vmax in (0.5,1.,2.,np.inf):
                if np.isfinite(vmax):
                    if edge<q*vmax+1.e-8:
                        continue
                    sel=(gaps<=q*vmax)
                    w=parts[sel]
                    levels=int(sum(sel))
                else:
                    w=W
                    levels=-1
                G=(w.conj().T@w)*(12/abs(n))
                def val(a,b):
                    return float(np.linalg.norm(w@np.array([a,b]))**2*12/abs(n))
                c=np.cos(q/2)
                site=val(c,1.)
                raw=val(1.,c)
                result.append([L,h,p,m,E0,n,vmax,levels,len(out),edge,gaps[0],err,
                               G[0,0].real,G[1,1].real,G[0,1].real,G[0,1].imag,site,raw])
                if vmax in (.5,np.inf):
                    print(p,m,n,vmax,"site %.7g raw %.7g"%(site,raw),flush=True)
    with open(save,"w",newline="") as f:
        c=csv.writer(f,lineterminator="\n")
        c.writerow("L h parity m0 E0 n vmax count size edge gap residual BB FF ReBF ImBF site raw".split())
        c.writerows(result)
    print("saved",save,"elapsed",round(perf_counter()-start,2),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("length",type=int)
    parser.add_argument("--count",type=int,default=20)
    parser.add_argument("--output",default=".")
    parser.add_argument("--modes",type=int,default=3)
    parser.add_argument("--fields",type=float,nargs="+",default=list(FIELDS))
    args=parser.parse_args()
    assert 2*args.modes<args.length
    np.random.seed(1049)
    for field in args.fields:
        ms=[j for k in range(1,args.modes+1) for j in (k,-k)]
        outname=f"stress_{args.length}_{round(1000*field)}.csv"
        report(args.length,field,args.count,ms,Path(args.output)/outname)
