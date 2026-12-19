"""Two independent ball-arithmetic certificates for the ten-bit signed channel."""
from flint import ctx,fmpq
from cross import spacing,transfer,signs
from direct import direct
from signed import params,determinant
import speeds

Q=2*10**36
H=(Q,478715771199361716496266280815092072,
   -716248314730477947240620483266529900,
   1324271870121948994245492023597617374)
M=360660839830944077260742319667032066
G=41353789190795424797200166816670289
MU=1699*Q//1000
SLOPE=11*Q//1000
WEIGHT=fmpq(-3,2)
POINTS=[0,fmpq(1,4),fmpq(3,5),fmpq(6,5),3,10]


def run():
    ctx.prec=1344
    a,b=map(determinant,params())
    assert b<0<a
    r=(WEIGHT*a/b).sqrt()
    print("wall amplitude",r.str(17))
    print("Q",Q,"h",H,"m",M,"wall gap",G,"field",0)
    kw=dict(wall_gap=G,wall_weight=WEIGHT)
    B,z=transfer(10,H,M,**kw)
    tail=spacing(10,H,M,MU,SLOPE,z)
    print("normalized energy",(z/Q).str(21),"competitor tail from",tail)
    for method,A in (("recurrence",B),("powers",direct(10,H,M,**kw))):
        assert A.overlaps(B)
        sig=signs(A*Q,POINTS)
        assert all(x*y<0 for x,y in zip(sig,sig[1:]))
        print(method," ".join("%.10g"%float(x) for x in sig))
    print("ten simple crossings of each slope sign, leading free c = 5")
    vals=speeds.calc(B*Q,POINTS,joint=a)
    print("speed ratio",(max(vals)/min(vals)).str(14))


if __name__=="__main__":
    run()
