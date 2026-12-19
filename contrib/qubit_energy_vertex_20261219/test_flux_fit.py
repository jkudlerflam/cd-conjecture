"""Direct Wick sums for two folded sectors, both signs and all placements."""
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from flux_fit import weight,pack,save,read,analyse,SETS


def generate(L):
    _,_,W=weight(L)
    lo=np.flatnonzero(W[-1])[-1]+2
    centres=np.arange(lo+1,L-lo-1)
    bonds=np.arange(lo,L-lo-1)
    x=np.arange(L)+.5

    def K(x,y):
        t=x[:,None]-y[None,:]
        k=np.pi/L
        return -(k/(2*np.sin(k*np.where(t==0,1.,t)/2)))**2

    C=np.zeros((12,12))
    H=np.zeros((len(bonds),12,12))
    J=np.zeros((len(centres),12,12))
    speeds=np.array([.059,.303])
    for v,s,f in zip(speeds,[1,-1],[[.3,.4,-.55,.7],[.2,-.35,.5,.6]]):
        amps={1:np.array(f),-1:np.array(f)*s*np.array([1,1,-1,-1])}
        for u,h in amps.items():
            for t,g in amps.items():
                overlap=np.outer(h,g)
                C+=np.kron(W@K(u*x,t*x)@W[:,::-1].T,overlap)
                for r in (1,-1):
                    for y,out,factor in [(bonds+1.,H,v),(centres+.5,J,r*v*v)]:
                        left=K(r*y,u*x)@W.T
                        right=K(r*y,t*x)@W[:,::-1].T
                        out+=factor/(2*np.pi)*np.einsum(
                            "mi,mj,ab->miajb",left,right,overlap).reshape(out.shape)
    return pack(L,C,H,J,bonds,centres),speeds


if __name__=="__main__":
    for L in (128,256):
        data,v=generate(L)
        errs=[]
        with TemporaryDirectory() as temp:
            path=Path(temp)/"data.csv"
            save(path,data)
            for name,sub in SETS.items():
                fit,M,N=analyse(read(path),sub)
                errs.extend([fit[0],*abs(fit[3:]-np.tile(v,2))])
                for out in (M,N):
                    errs.extend([*abs(out[:4]-np.tile(v,2)),*out[4:6],
                                 *abs(out[6:]-np.diag(v**2).ravel())])
        print(L,"all absolute errors below 1e-10")
        assert max(errs)<1.e-10
