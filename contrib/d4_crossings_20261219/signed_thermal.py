"""Thermal coefficients of the two signed examples in cell momentum."""
from flint import ctx,arb
from cross import transfer
from signed import params,determinant
from speeds import calc
import ten
import twelve


def check(p,n,field):
    a,b=map(determinant,params())
    assert b<0<a
    B,_=transfer(n,p.H,p.M,field,wall_weight=p.WEIGHT,wall_gap=p.G)
    vs=calc(B*p.Q,p.POINTS,False,joint=a)
    D=arb.pi()*sum(1/v for v in vs)/6
    assert D.rel_accuracy_bits()>95
    print("bits",n,"period",n+4,"thermal constant",D.str(15))


if __name__=="__main__":
    ctx.prec=1792
    check(ten,10,0)
    check(twelve,12,twelve.FIELD)
