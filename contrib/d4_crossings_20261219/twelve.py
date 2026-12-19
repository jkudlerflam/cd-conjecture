"""Twelve-bit signed channel, checked by two ball arithmetic implementations."""
from flint import ctx,fmpq
from cross import spacing,transfer,signs
from direct import direct
from signed import params,determinant
import speeds

Q=2*10**58
H=(Q,2742645499821247478953789141482053254197622732947800488832,
   -6131396588307084168460144504803657592140600882063506508058,
   11209188722650602108448536919530141178503731387741586152628)
M=4501798298210684327505899293470164438524356935096921935696
FIELD=15033314668117453005420825740790832460209224063462769930
G=279885769672970447982096584883077176491007172136148393425
WEIGHT=fmpq(-27,20)
MU=16836*Q//10000
SLOPE=7*Q//1000
POINTS=[0,fmpq(1,4),fmpq(3,5),1,2,4,10]


def run():
    ctx.prec=1792
    a,b=map(determinant,params())
    assert b<0<a
    r=(WEIGHT*a/b).sqrt()
    print("wall amplitude",r.str(17))
    print("Q",Q,"h",H,"m",M,"wall gap",G,"field",FIELD)
    kw=dict(wall_gap=G,wall_weight=WEIGHT)
    B,z=transfer(12,H,M,FIELD,**kw)
    tail=spacing(12,H,M,MU,SLOPE,z,FIELD)
    print("normalized energy",(z/Q).str(21),"competitor tail from",tail)
    for method,A in (("recurrence",B),("powers",direct(12,H,M,FIELD,**kw))):
        assert A.overlaps(B)
        sig=signs(A*Q,POINTS)
        assert all(x*y<0 for x,y in zip(sig,sig[1:]))
        print(method," ".join(x.str(9) for x in sig))
    print("twelve simple crossings of each slope sign, leading free c = 6")
    vals=speeds.calc(B*Q,POINTS,joint=a)
    assert all(i==j or v<w or w<v for i,v in enumerate(vals) for j,w in enumerate(vals))
    print("speed ratio",(max(vals)/min(vals)).str(14))


if __name__=="__main__":
    run()
