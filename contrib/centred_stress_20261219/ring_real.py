"""Real blocks for periodic four-term qubit response, one independent task per mode."""
from ring_currents import NAMES, PAIRS, DELTA, R, sources
from ring_measure import FIELDS
import argparse
from contextlib import ExitStack
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter
import csv
import os
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh, LinearOperator, cg


def reflect(o):
    rev = np.zeros_like(o.rep)
    for j in range(o.L):
        rev |= ((o.rep>>j)&1)<<((-j)%o.L)
    return np.divmod(o.address[rev],o.L)


def basis(o,reflection,ids,m):
    dest,shift = reflection
    j = np.searchsorted(ids,dest[ids])
    n = len(j)
    i = np.arange(n,dtype=np.int32)
    assert np.array_equal(ids[j],dest[ids]) and np.array_equal(j[j],i)
    phase = (o.down[ids]%4)*(np.pi/2)+2*np.pi*((m*shift[ids])%o.L)/o.L
    d = np.exp(.5j*phase)
    a = i[i<j]
    b = j[a]
    assert np.max(abs(d[a]**2-d[b]**2),initial=0.)<1.e-12
    d[a] /= np.sqrt(2)
    d[b] = -1j*d[a]
    rows = np.r_[i,a,b]
    cols = np.r_[i,b,a]
    val = np.r_[d,1j*d[a],d[a]]
    return csr_matrix((val,(rows,cols)),shape=(n,n))


def block(b,reflection,m):
    H,ids = b.block(m)
    U = basis(b.orb,reflection,ids,m)
    A = U.getH().tocsr()@(H@U)
    assert np.max(np.abs(A.data.imag),initial=0.)<1.e-10
    M = csr_matrix((A.data.real.copy(),A.indices,A.indptr),shape=A.shape)
    M.eliminate_zeros()
    return M,U,ids


def partner(L,p,m):
    # Antiunitary with Z applied on every odd site.
    assert L%2==0
    return (p*(L//2)-m)%L


def lowest(H,k,seed):
    n = H.shape[0]
    if n<=260 or k+2>=n:
        return eigh(H.toarray())
    v = np.random.default_rng(seed).standard_normal(n)
    E,U = eigsh(H,k=k,v0=v,tol=2.e-12,which="SA")
    err = np.linalg.norm(H@U-U*E,axis=0).max()
    assert err<1.e-8
    return E,U


def inverse(H,E0,V,count,seed,powers=False):
    E,U = lowest(H,count,seed)
    gap = E-E0
    assert gap.min()>-1.e-8
    keep = gap>1.e-8
    if len(E)<H.shape[0]:
        def apply(x):
            return H@x-E0*x+U@((1-gap)*(U.T@x))
        M = LinearOperator(H.shape,matvec=apply,dtype=float)

    def solve(B):
        amp = U.T@B
        parts = amp[keep]/gap[keep,None]
        W = U[:,keep]@parts
        if len(E)<H.shape[0]:
            rhs = B-U@amp
            for i in range(B.shape[1]):
                x,flag = cg(M,rhs[:,i],atol=2.e-12,rtol=5.e-12,maxiter=3500)
                assert flag==0
                W[:,i] += x-U@(U.T@x)
        res = H@W-E0*W-B+U[:,~keep]@amp[~keep]
        return W,parts,np.linalg.norm(res)

    W,parts,err = solve(V)
    assert err<1.e-8
    edge = gap[-1] if len(E)<H.shape[0] else np.inf
    out = (gap[keep],parts,W,err,edge)
    if not powers:
        return out
    Z,_,err2 = solve(W)
    assert err2<1.e-8*max(1,np.linalg.norm(W))
    # The matrices contain the raw source Gram and powers 1 through 4
    # of the reduced inverse. Low-level amplitudes are V overlaps.
    mats = [V.T@V,V.T@W,W.T@W,W.T@Z,Z.T@Z]
    mats = [(m+m.T)/2 for m in mats]
    return out,(mats,err2,parts*gap[keep,None])


class Work:
    def __init__(self,L):
        self.o = R.Orbits(L)
        self.reflection = reflect(self.o)
        self.key = None

    def use(self,p,h):
        if (p,h)!=self.key:
            self.b = None
            self.b = R.Bonds(self.o,p,DELTA,h)
            self.key = (p,h)
        return self.b


cache = None


def worker(args):
    global cache
    L,h,p,m,n,E0,psi,count,powers = args
    if cache is None or cache.o.L!=L:
        cache = Work(L)
    b = cache.use(p,h)
    mt = (m-n)%L
    H,U,ids = block(b,cache.reflection,mt)
    seed = 1049+L*(m+L*p)+n
    if n==0:
        e,v = lowest(H,1,seed)
        return p,m,e[0]
    V = sources(b,psi[0],psi[1],mt,ids,n,h)
    real = U.getH()@V
    assert np.linalg.norm(real.imag)<1.e-9
    del U,V
    out = inverse(H,E0,real.real.copy(),count,seed,powers)
    if powers:
        out,(mats,err2,amps) = out
    gaps,parts,W,err,edge = out
    q = 2*np.pi*abs(n)/L
    G = W.T@W
    data = [a for i,j in PAIRS for a in (G[i,j],0.)]
    current = [L,h,p,m,E0,n,err,*data]
    frames = []
    for vmax in (.5,1.,2.,np.inf):
        if np.isfinite(vmax):
            if edge<q*vmax+1.e-8:
                continue
            w = parts[gaps<=q*vmax,:2].copy()
            levels = len(w)
        else:
            w = W[:,:2].copy()
            levels = -1
        w[:,1] *= 2*h
        P = (12/abs(n))*(w.T@w)
        c = np.cos(q/2)
        site = (12/abs(n))*np.linalg.norm(w@np.array([c,1.]))**2
        raw = (12/abs(n))*np.linalg.norm(w@np.array([1.,c]))**2
        frames.append([L,h,p,m,E0,n,vmax,levels,H.shape[0],edge,gaps[0],err,
                       P[0,0],P[1,1],P[0,1],0.,site,raw])
    if not powers:
        return current,frames
    sums = [[L,h,p,m,E0,n,err,err2,r]+[Q[i,j] for i,j in PAIRS] for r,Q in enumerate(mats)]
    modes = [[L,h,p,m,E0,n,index,gap,*v] for index,(gap,v) in enumerate(zip(gaps,amps))]
    return current,frames,sums,modes


def conjugate(result):
    """Transport one real solution, choosing the transported target eigenbasis."""
    current,frames,*extra = result
    L,h,p,m,E0,n = current[:6]
    prefix = [L,h,p,partner(L,p,m),E0,-n]
    signs = [1,1,1,-1,-1]
    pairs = [signs[i]*signs[j] for i,j in PAIRS]
    assert len(current)==7+2*len(pairs)
    data = [value*pairs[i//2]*(-1 if i%2 else 1)
            for i,value in enumerate(current[7:])]
    new = prefix+[current[6]]+data
    # Both stress columns are even and all overlaps are real in this basis.
    mapped = [prefix+row[6:] for row in frames]
    if not extra:
        return new,mapped
    sums,modes = extra
    def transport(rows,k,factors):
        assert all(len(row)==k+len(factors) for row in rows)
        return [prefix+row[6:k]+[a*b for a,b in zip(row[k:],factors)]
                for row in rows]
    return new,mapped,transport(sums,9,pairs),transport(modes,8,signs)


def run(L,h,count,save,dispatch,powers=False,paired=False):
    start = perf_counter()
    scan = [(L,h,p,m,0,None,None,1,powers)
            for p in (0,1) for m in range(L) if m<=partner(L,p,m)]
    levels = []
    for p,m,e in dispatch(worker,scan):
        print("min",L,h,p,m,partner(L,p,m),e,round(perf_counter()-start,1),flush=True)
        for a in sorted({m,partner(L,p,m)}):
            levels.append((e,p,a))
    assert len(levels)==2*L
    E0 = min(levels)[0]
    labels = sorted((p,m) for e,p,m in levels if e<E0+1.e-8)
    print("ground",L,h,E0,labels,flush=True)
    parent = Work(L)
    tasks = []
    for p,m in labels:
        other = partner(L,p,m)
        if paired and m>other:
            continue
        H,U,ids = block(parent.use(p,h),parent.reflection,m)
        E,v = lowest(H,3,1101+m+L*p)
        assert abs(E[0]-E0)<1.e-8 and E[1]-E0>1.e-8
        psi = ids,U@v[:,0]
        del H,U,v
        for n in (1,-1,2,-2,3,-3):
            if paired and m==other and n<0:
                continue
            tasks.append((L,h,p,m,n,E0,psi,count,powers))
    del parent
    assert len(tasks)*(2 if paired else 1)==6*len(labels)
    def responses():
        for result in dispatch(worker,tasks):
            yield "mode",result
            if paired:
                yield "transport",conjugate(result)
    short = str(round(h*1000))
    with ExitStack() as files, open(save/f"currents_{L}_{short}.csv","w",newline="") as cf, \
         open(save/f"stress_{L}_{short}.csv","w",newline="") as sf:
        cw = csv.writer(cf,lineterminator="\n")
        sw = csv.writer(sf,lineterminator="\n")
        header = [NAMES[i]+"_"+NAMES[j]+"_"+t for i,j in PAIRS for t in ("re","im")]
        cw.writerow("L h parity m0 E0 n residual".split()+header)
        sw.writerow("L h parity m0 E0 n vmax count size edge gap residual BB FF ReBF ImBF site raw".split())
        if powers:
            def writer(stem,header):
                f = files.enter_context(open(save/f"{stem}_{L}_{short}.csv","w",newline=""))
                w = csv.writer(f,lineterminator="\n")
                w.writerow(header)
                return w
            pw = writer("powers","L h parity m0 E0 n residual residual2 r".split()+
                        [NAMES[i]+"_"+NAMES[j] for i,j in PAIRS])
            lw = writer("levels","L h parity m0 E0 n index gap".split()+["amp_"+s for s in NAMES])
        for kind,result in responses():
            if powers:
                current,frames,sums,modes = result
                pw.writerows(sums)
                lw.writerows(modes)
            else:
                current,frames = result
            cw.writerow(current)
            sw.writerows(frames)
            print(kind,current[:7],"elapsed",round(perf_counter()-start,1),flush=True)
    print("done",L,h,round(perf_counter()-start,1),flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("length",type=int)
    parser.add_argument("--count",type=int,default=20)
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--output",type=Path,default=Path("."))
    parser.add_argument("--fields",type=float,nargs="+",default=list(FIELDS))
    parser.add_argument("--powers",action="store_true")
    parser.add_argument("--paired",action="store_true",
                        help="compute one response in each staggered-conjugate pair")
    args = parser.parse_args()
    assert args.length>=8 and args.length%2==0
    assert 1<=args.workers<=int(os.getenv("SLURM_CPUS_PER_TASK",os.cpu_count()))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for field in args.fields:
            run(args.length,field,args.count,args.output,pool.map,args.powers,args.paired)
