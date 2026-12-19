"""Calibrate the mixed flux against both measured energy sign blocks."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from numpy.linalg import eigh,norm,svd
from fit import regress,shapes,weight,window


def middle(L,centres):
    _,w,W=weight(L)
    x=np.arange(L)+.5
    y=centres[:,None]+.5
    def K(z):
        k=np.pi/L
        return (k/(2*np.sin(k*np.where(z==0,1.,z)/2)))**2
    dl,bl=[K(y+s*x)@W.T for s in (-1,1)]
    dr,br=[K(y+s*x)@W[:,::-1].T for s in (-1,1)]
    mul=lambda u,v:u[:,:,None]*v[:,None,:]
    p=mul(dl,dr)-mul(bl,br)
    q=mul(bl,dr)-mul(dl,br)
    filt=np.zeros((3,len(centres)))
    for j,r in enumerate(L//2+np.arange(-1,2)*(L//32)):
        for a in (r-1,r):
            i,f=window(a,w)
            ix=i-centres[0]
            assert min(ix)>=0 and max(ix)<len(centres)
            filt[j,ix]+=f/2
    np.testing.assert_allclose(filt.sum(axis=1),1.)
    np.testing.assert_allclose(filt@(centres+.5),L//2+np.arange(-1,2)*(L//32))
    return p,q,filt


def pack(L,c,h,v,bonds,centres):
    d,b,p,q,fh=shapes(L,bonds)
    r,s,fv=middle(L,centres)
    def flat(F,Z):
        return np.tensordot(F,Z,axes=1)
    def mat(F,Z):
        return flat(F,Z).reshape(3,3,4,3,4).transpose(0,1,3,2,4)
    C=c.reshape(3,4,3,4).transpose(0,2,1,3)
    return (d,b,flat(fh,p),flat(fh,q),flat(fv,r),flat(fv,s),
            C,2*np.pi*mat(fh,h),2*np.pi*mat(fv,v))


def load(path,prior):
    with np.load(path,allow_pickle=False) as f,np.load(prior,allow_pickle=False) as old:
        meta=json.loads(str(f["extra"]))
        base=json.loads(str(old["extra"]))
        for k in ("run","probes","tag","record_sha256","source_sha256"):
            assert meta[k]==base[k]
        assert meta["probes"]==["n","D1","K1","D2"]
        assert meta["run"]["model"]==dict(name="fourterm",delta=.1875,hfield=1.783)
        assert max(meta["entropy_err"],meta["internal_err"])<1.e-8
        print(meta["tag"],meta["source_sha256"],meta["record_sha256"])
        L=meta["run"]["L"]
        _,w,W=weight(L)
        for data in (f,old):
            np.testing.assert_allclose(data["W"],W,atol=1.e-14)
            assert int(data["width"])==w
        lo=np.flatnonzero(W[-1])[-1]+2
        centres=f["bonds"]
        bonds=old["bonds"]
        np.testing.assert_array_equal(centres,np.arange(lo+1,L-lo-1))
        np.testing.assert_array_equal(bonds,np.arange(lo,L-lo-1))
        err=max(np.max(abs(f[k]-old[k])) for k in ("a","b","c"))
        assert err<1.e-10
        mix=np.outer(np.tile([1,1,-1,-1],3),np.tile([1,1,-1,-1],3))<0
        signal=np.max(abs(f["v"][:,mix]))
        null=np.max(abs(f["v"][:,~mix]))
        print("entropy %.4g internal %.4g overlap %.4g mean %.4g"%
              (meta["entropy_err"],meta["internal_err"],err,np.max(abs(f["h"]))))
        print("raw maximum allowed %.6g forbidden %.6g"%(signal,null))
        return pack(L,f["c"],old["v"],f["v"],bonds,centres)


def save(path,packed):
    d,b,p,q,r,s,C,H,J=packed
    labels=[f"{k}{i}{j}" for k in "CHJ" for i,j in np.ndindex(4,4)]
    with open(path,"w",newline="") as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerow(["mid","left","right","d","b","p","q","r","s",*labels])
        for a,i,j in np.ndindex(3,3,3):
            t=a,i,j
            values=[d[i,j],b[i,j],p[t],q[t],r[t],s[t],
                    *C[i,j].flat,*H[t].flat,*J[t].flat]
            writer.writerow([*t,*map(float,values)])
    for a,b in zip(packed,read(path)):
        np.testing.assert_array_equal(a,b)


def read(path):
    x=np.loadtxt(path,delimiter=",",skiprows=1)
    assert x.shape==(27,57) and np.isfinite(x).all()
    np.testing.assert_array_equal(x[:,:3],list(np.ndindex(3,3,3)))
    x=x.reshape(3,3,3,57)
    d,b,p,q,r,s=[x[...,i] for i in range(3,9)]
    C,H,J=[x[...,i:i+16].reshape(3,3,3,4,4) for i in (9,25,41)]
    for a in (d,b,C):
        assert np.all(a==a[0])
    return d[0],b[0],p,q,r,s,C[0],H,J


def frame(A,U):
    val,Q=eigh(A)
    if val[0]<=0:
        raise ValueError("nonpositive metric")
    R=Q/np.sqrt(val)
    v,Z=eigh(R.T@U@R)
    return R@Z,v


def spectra(F,left,right):
    W,a=left
    Z,b=right
    D=W.T@F@Z
    abs_sq=svd(D,compute_uv=False)[::-1]
    abs_u=np.full(2,np.nan)
    if min(*a,*b)>0:
        abs_u=svd(D/np.sqrt(np.outer(a,b)),compute_uv=False)[::-1]
    cross=norm(D-np.diag(np.diag(D)))/norm(D)
    defect=norm(a[:,None]*D-D*b[None,:])/norm(D)/max(*abs(a),*abs(b))
    return np.r_[np.sqrt(abs_sq),abs_u,cross,defect,abs(D).ravel()]


def analyse(data,sub):
    d,b,p,q,r,s,C,H,J=data
    edge,mid=sub
    i=edge,edge
    j=mid,edge,edge
    energy=[]
    for u in [slice(2),slice(2,4)]:
        A,B=regress(d[i],b[i],-C[i+(u,u)])[0]
        U,V=regress(p[j],q[j],H[j+(u,u)])[0]
        energy.append(frame(A,U))
    plus=J[j][...,:2,2:]
    minus=J[j][...,2:,:2].swapaxes(-1,-2)
    a=r[j].ravel()
    assert np.all(a>0)
    z=np.concatenate([v.reshape(-1,4)/a[:,None] for v in (plus,minus)])
    g=(s[j]/r[j]).ravel()
    design=np.column_stack((np.ones(2*len(a)),np.r_[g,-g]))
    pars=np.linalg.lstsq(design,z,rcond=None)[0]
    M,N=pars.reshape(2,2,2)
    return (np.r_[norm(design@pars-z)/norm(z),np.linalg.cond(design),
                  norm(N-M)/norm(M),*energy[0][1],*energy[1][1]],
            spectra(M,*energy),spectra(N,*energy))


SETS={"all":(slice(3),slice(3)), "inner":(slice(1,3),slice(3)),
      "centre":(slice(3),slice(1,2))}


def report(data):
    J=data[-1]
    ix=np.outer([1,1,-1,-1],[1,1,-1,-1])<0
    print("filtered 2pi maximum allowed %.6g forbidden %.6g"%
          (np.max(abs(J[...,ix])),np.max(abs(J[...,~ix]))))
    print("fit: err condition relative_N-M plus_v1 plus_v2 minus_v1 minus_v2")
    print("M,N: sqrt_A_1 sqrt_A_2 U_1 U_2 offdiag intertwining |D|_11 12 21 22")
    for name,sub in SETS.items():
        for k,row in zip(("fit","M","N"),analyse(data,sub)):
            print(name,k," ".join("%.8g"%v for v in row))


if __name__=="__main__":
    raw=len(sys.argv)==4 and sys.argv[1].endswith(".npz")
    if raw:
        data=load(*sys.argv[1:3])
        save(sys.argv[3],data)
    for path in sys.argv[3:] if raw else sys.argv[1:]:
        report(read(path))
