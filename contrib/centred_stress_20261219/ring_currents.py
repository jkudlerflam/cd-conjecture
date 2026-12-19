"""Inverse Gram matrix of the qubit energy and four fixed candidate currents."""
from ring_measure import R, FIELDS, DELTA, ground, low, modes, measure
from pathlib import Path
from time import perf_counter
import argparse
import csv
import numpy as np

NAMES = ("B", "n", "D1", "K1", "D2")
PAIRS = [(i,j) for i in range(5) for j in range(i,5)]


def sources(b, ids, psi, mt, out, n, h):
    o = b.orb
    L = o.L
    q = 2*np.pi*n/L
    V = np.zeros((len(out),5),complex)
    V[:,:2] = modes(b,ids,psi,mt,out,n,h)
    V[:,1] /= 2*h
    rotation = np.exp(2j*np.pi*mt*np.arange(L)/L)
    index = np.full(len(o.rep),-1,int)
    index[out] = np.arange(len(out))
    x = o.rep[ids]
    norm = np.sqrt(o.period[ids])
    for j in range(L):
        z = 1-2*((x>>j)&1)
        for dist in (1,2):
            k = (j+dist)%L
            y = 1-2*((x>>k)&1)
            dest,shift = np.divmod(o.address[x^((1<<j)|(1<<k))],L)
            idx = index[dest]
            live = (idx>=0)&(z!=y)
            phase = np.exp(1j*q*(j+dist/2))
            if dist==1:
                phase *= np.cos(q/2)
            vec = (phase*psi*rotation[shift]*norm/np.sqrt(o.period[dest]))[live]
            np.add.at(V[:,2 if dist==1 else 4],idx[live],1j*y[live]*vec)
            if dist==1:
                np.add.at(V[:,3],idx[live],vec)
    return V


def run(L, h, count, save):
    start = perf_counter()
    o = R.Orbits(L)
    E0,labels = ground(o,h)
    print(L,h,"ground",E0,labels,round(perf_counter()-start,2),flush=True)
    rows = []
    for p,m in labels:
        b = R.Bonds(o,p,DELTA,h)
        H,ids = b.block(m)
        e,u = low(H,3)
        assert abs(e[0]-E0)<1.e-8 and e[1]-E0>1.e-8
        for n in [1,-1,2,-2,3,-3]:
            mt = (m-n)%L
            H,out = b.block(mt)
            V = sources(b,ids,u[:,0],mt,out,n,h)
            gaps,parts,W,err,edge = measure(H,E0,V,count)
            G = W.conj().T@W
            data = [a for i,j in PAIRS for a in (G[i,j].real,G[i,j].imag)]
            rows.append([L,h,p,m,E0,n,err,*data])
            print(L,h,p,m,n,"residual %.3g"%err,flush=True)
    with open(save,"w",newline="") as f:
        c = csv.writer(f,lineterminator="\n")
        header = [NAMES[i]+"_"+NAMES[j]+"_"+t for i,j in PAIRS for t in ("re","im")]
        c.writerow("L h parity m0 E0 n residual".split()+header)
        c.writerows(rows)
    print(save,"elapsed",round(perf_counter()-start,2),flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("length",type=int)
    parser.add_argument("--count",type=int,default=20)
    parser.add_argument("--output",default=".")
    parser.add_argument("--fields",type=float,nargs="+",default=list(FIELDS))
    args = parser.parse_args()
    assert args.length>=8
    np.random.seed(1049)
    for field in args.fields:
        name = f"currents_{args.length}_{round(1000*field)}.csv"
        run(args.length,field,args.count,Path(args.output)/name)
