"""Arb enclosures of the simple velocities, in spin units per cell momentum."""
from flint import arb,arb_poly,arb_mat,acb_mat,fmpq,ctx
from cross import transfer
from radii import CASES

DJOINT=fmpq(321377774002135063094444672,26150330567889477599792944153825)


def interpolate(values):
    n=len(values)
    W=arb_mat([[i**j for j in range(n)] for i in range(n)])
    a=W.solve(arb_mat([[v] for v in values]))
    return arb_poly([a[i,0] for i in range(n)])


def zero(poly,l,r):
    a,b=arb(l),arb(r)
    x,y=poly(a),poly(b)
    assert x*y<0
    for _ in range(180):
        p=(a+b)/2
        v=poly(p)
        if x*v<0:
            b,y=p,v
        else:
            assert y*v<0
            a,x=p,v
    return a.union(b)


def calc(B,points,display=True,*,joint=DJOINT):
    n=B.nrows()
    A=(B-B.transpose())/2
    S=(B+B.transpose())/2
    vals=[]
    traces=[]
    for j in range(n+1):
        M=acb_mat(S*j)+acb_mat(A)*1j
        p=M.charpoly()
        assert p[0].imag.contains(0) and p[1].imag.contains(0)
        vals.append(p[0].real)      # n even
        traces.append(-p[1].real)  # tr adj M
    q=interpolate(vals)
    d=interpolate(traces)
    assert all(q[i].contains(0) for i in range(1,n+1,2))
    assert all(d[i].contains(0) for i in range(0,n+1,2))
    speeds=[]
    for l,r in zip(points,points[1:]):
        t=zero(q,l,r)
        k=t.atan()/arb.pi()
        v=8*joint*(1+t*t).sqrt()*abs(q.derivative()(t)/d(t))
        assert k>0 and v>0 and k.rel_accuracy_bits()>100 and v.rel_accuracy_bits()>100
        speeds.append(v)
        if display:
            print("  k/pi",k.str(14),"speed",v.str(14))
    assert 2*len(speeds)==n
    return speeds


def run():
    ctx.prec=1024
    examples={2:((2,4,-6,6,-5),2,fmpq(71,50),[0,2]),**CASES}
    for n,(data,mu,s,points) in examples.items():
        B,_=transfer(n,data[:4],*data[4:])
        print("n",n)
        vs=calc(B,points)
        density=arb.pi()*sum(1/v for v in vs)/6
        ratio=max(vs)/min(vs)
        assert all(i==j or v<w or w<v for i,v in enumerate(vs) for j,w in enumerate(vs))
        print("  speed ratio",ratio.str(14),"thermal coefficient",density.str(14))


if __name__=="__main__":
    run()
