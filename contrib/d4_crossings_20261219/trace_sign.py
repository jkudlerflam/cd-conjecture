"""A common-speed test using only two trace coefficients and crossing signs."""
from flint import ctx, arb, arb_mat, arb_poly
from bezout import kernel
from cross import col
from radii import CASES
from speeds import zero
from tilt import exterior
import equal
import ten
import twelve
import one_twelve


def polynomials(B):
    m=B.nrows()//2
    # Characteristic polynomial at positive real z, as in COMMON_DEGREE.md.
    grid=range(1,m+2)
    values=[(B+B.transpose()*z).charpoly() for z in grid]
    xs=[-arb((1-z)**2)/(4*z) for z in grid]
    def reconstruct(y):
        V=arb_mat([[t**i for i in range(len(y))] for t in xs[:len(y)]])
        return arb_poly(V.solve(col(y)).entries())
    Q=reconstruct([p[0]/(4*z)**m for z,p in zip(grid,values)])
    D=reconstruct([-p[1]/((1+z)*(4*z)**(m-1)) for z,p in zip(grid,values[:-1])])
    return Q,D


def test(B,points,name,possible=False):
    Q,D=polynomials(B)
    m=B.nrows()//2
    a=[D[j]/D[0] for j in range(m)]
    assert 1+sum(x for x in a[1:] if not x>0)>0
    top=a[-1]
    if possible:
        assert top>1
        print(name,"passes coefficient test",top.str(9))
        return
    assert top<1
    grid=[1/(1+arb(t)**2) for t in reversed(points)]
    xs=[zero(Q,l,r) for l,r in zip(grid,grid[1:])]
    assert len(xs)==m
    ratio=(-1)**(m-1)*top
    for x in xs:
        ratio*=x
    jumps=[(-1)**(m-1-j)*(x.sqrt()-ratio/x.sqrt()) for j,x in enumerate(xs)]
    assert all(not w.contains(0) for w in jumps)
    pos=sum(t for t in jumps if t>0)
    neg=sum(-t for t in jumps if t<0)
    assert pos>neg>0
    factor=pos/neg
    print(name,"top",top.str(7),"speed ratio at least",factor.str(8))


def run():
    ctx.prec=1792
    for n in (4,6,8):
        data,mu,slope,points=CASES[n]
        B,z=kernel(n,data[:4],*data[4:])
        test(B,points,"ordinary "+str(n))
    for n,case in ((10,ten),(12,twelve),(12,one_twelve)):
        args=(n,case.H,case.M,getattr(case,"FIELD",0))
        B,z=kernel(*args,wall_gap=case.G,wall_weight=case.WEIGHT)
        B*=case.Q
        if hasattr(case,"TAU"):
            u,v=exterior(*args,z)
            B+=u*v.transpose()*case.TAU
        test(B,case.POINTS,case.__name__)
    L=equal.L
    for i in (0,1):
        B,z=kernel(4,(-30*L,-2*(int(equal.PREFIX)+i),12*L,-40*L),-8*L)
        test(B,None,"common bracket end "+str(i),True)


if __name__=="__main__":
    run()
