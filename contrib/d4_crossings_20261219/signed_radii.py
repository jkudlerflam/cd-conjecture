"""Signed-wall relative boxes including independent wall gap and source strength."""
from flint import arb,ctx,fmpq
import ten
import twelve
from cross import transfer,path,signs
from radii import bounds,multi,errors


def inputs(p):
    return p.H+(p.M,)+((p.FIELD,) if hasattr(p,"FIELD") else ())


def displaced(p,a,N):
    data=inputs(p)
    assert len(a)==len(data)+2
    y=[2*v*(N+j) for j,v in zip(a,data)]
    g=p.G*2*(N+a[-2])
    weight=p.WEIGHT*fmpq(N+a[-1],N)**2
    field=y[5] if len(y)>5 else 0
    B,z=transfer(2*(len(p.POINTS)-1),y[:4],y[4],field,
                 wall_gap=g,wall_weight=weight)
    return B*(2*N*p.Q),z,y,field


def sample(p,a,N,grid):
    B,z,y,field=displaced(p,a,N)
    n=B.nrows()
    D,A,V=path(n,y[:4],y[4],field,True)[0]
    q=(A(z)+V[0](z))/D.derivative()(z)
    B=B*(q*q)
    return B,[v/(1+arb(t))**n for t,v in zip(grid,signs(B,grid))]


def table(p,degree,N,grid):
    n=2*(len(grid)-1)
    coeff=inputs(p)
    assert p.Q==max(map(abs,p.H)) and 0<p.G<p.Q and -2<p.WEIGHT<0
    bounds(n,(coeff,p.MU,p.SLOPE,grid))
    d=len(coeff)+2
    return {a:sample(p,a,N,grid) for k in range(degree+1) for a in multi(d,k)}

def certify(p,lo,hi,vec):
    n=2*(len(p.POINTS)-1)
    grid=p.POINTS[:-1]+[10**9]
    if n==12:
        grid[4:6]=[fmpq(7,4),fmpq(15,4)]
    N=10**94
    tab=table(p,1,N,grid)
    assert len(vec)==len(inputs(p))+2
    assert all(abs(j)==1 for j in vec)
    assert 0<lo<hi<fmpq(1,10**6)
    _,_,margins=errors(n,1,N,tab,points=grid,ceiling=400)
    R=arb(1)/10**16
    assert 1/arb(N)<R and arb(lo)<R<arb(1)/1000
    ratios=margins(R,arb(lo))
    print("n",n,"samples",len(tab),"radius",lo)
    print("relative bounds"," ".join(x.str(14) for x in ratios))
    assert all(t<1 for t in ratios)
    base=tab[(0,)*len(vec)][1]
    assert all(x*y<0 for x,y in zip(base,base[1:]))
    B,*_=displaced(p,[j*int(hi.numerator) for j in vec],int(hi.denominator))
    sig=signs(B,grid)
    assert all(v*w>0 for v,w in zip(sig[:-1],base[:-1]))
    top=((B+B.transpose())/2).det()
    assert top*sig[0]<0 if n%4==0 else top*sig[0]>0
    assert top*sig[-2]>0
    print("counter",hi,vec,"leading coefficient",top.str(8))
    print("simple positive squared roots",n//2-1,"leading charge",n//2-1)


if __name__=="__main__":
    ctx.prec=3072
    certify(ten,fmpq(41047529,10**42),fmpq(41047530,10**42),
            (-1,-1,1,1,1,1,-1))
    certify(twelve,fmpq(20663509,10**62),fmpq(20663510,10**62),
            (1,1,-1,-1,-1,-1,1,-1))
