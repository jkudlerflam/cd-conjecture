"""No group field or second source and one tied pair of walk amplitudes."""
from collections import defaultdict
from flint import ctx,arb,fmpq
import cross as C
import direct
import speeds
from tilt import exterior


N=8
Q=2*10**19
V=9509580145500094976
H=(Q,V,-19900161283356367984,V)
M=8026851196333283744
TAU=fmpq(-611136366979605648,10**25)
MU=Q*197//100
SLOPE=Q*184//10000
GRID=[0,fmpq(2,5),1,fmpq(5,2),8]


def explicit(n,h,m,field=0):
    """Propagate all Clifford words of the ground column, with no frame."""
    p,cols=direct.powers(n,h,m,field)
    z=C.intervals(p)[0]
    c=direct.coefficients(p,z)
    v=defaultdict(arb)
    col={(0,0,0):1}
    for j,weight in enumerate(c):
        for key,a in col.items():
            v[key]+=weight*a
        if j+1<len(c):
            col=direct.multiply(col,n,h,m,field)
    q=v[0,0,0]
    assert q>0 and (sum(a*a for a in v.values())-q).contains(0)
    def data(i,skip):
        # Pair V alpha_j with Z_c alpha_i V by orthogonality of the words.
        out=[]
        for j in range(n):
            y=arb(0)
            for (k,s,w),a in v.items():
                if k==skip:
                    continue
                r=w^(1<<j)^(1<<i)
                b=v.get((k,s,r))
                if b is not None:
                    minus=s+(w>>(j+1)).bit_count()+(r&((1<<i)-1)).bit_count()
                    y+=(-1)**minus*a*b
            out.append(y/q)
        return C.col(out)
    return data(n-1,n),data(0,0)


def run():
    ctx.prec=1024
    B,E=C.transfer(N,H,M)
    tail=C.spacing(N,H,M,MU,SLOPE,E)
    print("energy",(E/Q).str(21),"competitor tail",tail)
    A=direct.direct(N,H,M)
    L,R=exterior(N,H,M,0,E)
    l,r=explicit(N,H,M)
    assert A.overlaps(B) and l.overlaps(L) and r.overlaps(R)
    print("both exterior vectors and ordinary transfer overlap")
    for name,mat in [("frame",B*Q+L*R.transpose()*TAU),
                     ("words",A*Q+l*r.transpose()*TAU)]:
        y=C.signs(mat,GRID)
        assert all(a*b<0 for a,b in zip(y,y[1:]))
        print(name," ".join(t.str(9) for t in y))
    vs=speeds.calc(mat,GRID)
    print("speed ratio",(max(vs)/min(vs)).str(12))
    d=28*arb(2).sqrt()/141
    print("source phase slope",(-2*speeds.DJOINT*TAU/d).str(15))
    print("eight simple crossings per slope sign, leading free c = 4")


if __name__=="__main__":
    run()
