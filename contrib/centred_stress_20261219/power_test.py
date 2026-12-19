"""Check current moments, resolved overlaps, full residuals and symmetry."""
from ring_real import NAMES, PAIRS, inverse, partner
from pathlib import Path
from collections import defaultdict
import argparse
import csv
import numpy as np
from scipy.sparse import csr_matrix

HERE=Path(__file__).resolve().parent
SIG=np.outer([1,1,1,-1,-1],[1,1,1,-1,-1])


def independent():
    rng=np.random.default_rng(18108640)
    for size in (16,301):
        G=rng.standard_normal((size,size))
        Q,_=np.linalg.qr(G)
        s=np.arange(size)/size
        H=(Q*s)@Q.T
        V=rng.standard_normal((size,len(NAMES)))
        for E in (0.,-.01):
            base,(mats,err,amp)=inverse(csr_matrix(H),E,V,15,1049,True)
            x=Q.T@V
            gap=s-E
            for r,M in enumerate(mats):
                if r==0:
                    ref=V.T@V
                else:
                    z=gap>0
                    ref=x[z].T@(x[z]/gap[z,None]**r)
                np.testing.assert_allclose(ref,M,atol=1.e-7,rtol=1.e-8)
            for i,a in enumerate(amp):
                y=x[i+int(E==0)]
                np.testing.assert_allclose(np.outer(a,a),np.outer(y,y),atol=1.e-8,rtol=1.e-8)
    print("dense and deflated powers with and without a removed zero checked")


def key(r):
    return int(r["parity"]),int(r["m0"]),int(r["n"])


def matrix(r,suffix=""):
    M=np.zeros((5,5))
    for i,j in PAIRS:
        M[i,j]=M[j,i]=float(r[NAMES[i]+"_"+NAMES[j]+suffix])
    return M


def read(root,L,h,check=True):
    tag=f"{L}_{h}.csv"
    groups=defaultdict(dict)
    levels=defaultdict(list)
    e1,e2=0.,0.
    with (root/("powers_"+tag)).open() as f:
        for r in csv.DictReader(f):
            e1=max(e1,float(r["residual"]))
            e2=max(e2,float(r["residual2"]))
            groups[key(r)][int(r["r"])]=matrix(r)
    with (root/("levels_"+tag)).open() as f:
        # The first two cluster snapshots used bare probe names. Read those
        # columns positionally since "n" is also the signed momentum index.
        header=next(csv.reader(f))
        amps=["amp_"+s for s in NAMES]
        assert header[8:] in (list(NAMES),amps)
        for r in csv.DictReader(f,fieldnames=header[:8]+amps):
            levels[key(r)].append((float(r["gap"]),[float(r[n]) for n in amps]))
    if check:
        with (HERE/"currents"/("currents_"+tag)).open() as f:
            ref={key(r):matrix(r,"_re") for r in csv.DictReader(f)}
        assert ref.keys()==groups.keys()==levels.keys() and groups
        worst=0.
        for (p,m,n),v in groups.items():
            assert set(v)==set(range(5))
            np.testing.assert_allclose(v[2],ref[p,m,n],atol=1.e-7,rtol=1.e-7)
            gap,a=zip(*levels[p,m,n])
            assert min(gap)>0 and min(np.diff(gap))>=-1.e-10
            a=np.array(a)
            assert e1<1.e-8 and e2<1.e-6
            for r,M in v.items():
                scale=max(np.linalg.norm(M),1.)
                assert np.linalg.eigvalsh(M).min()>-1.e-9*scale
                test=groups[p,partner(L,p,m),-n][r]*SIG
                diff=np.linalg.norm(M-test)/scale
                assert diff<1.e-7
                worst=max(worst,diff)
                rest=M-a.T@(a/np.array(gap)[:,None]**r)
                assert np.linalg.eigvalsh(rest).min()>-1.e-8*scale
        print(L,h,len(groups),"residual %.3g %.3g partner %.3g"%(e1,e2,worst))
    return groups,levels


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=HERE/"powers")
    args=p.parse_args()
    independent()
    for path in sorted(args.root.glob("powers_*.csv"),key=lambda x:int(x.stem[7:].replace("_",""))):
        L,h=map(int,path.stem.split("_")[1:])
        read(args.root,L,h)
