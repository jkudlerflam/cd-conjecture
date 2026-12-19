"""Arb speed bounds from the MOVING.md coefficient enclosures."""
from flint import arb,ctx

ctx.prec=94


def speed(g):
    a=1600*g-arb("1692.740","0.06")
    b=arb(0,"0.02")
    c=arb("103.206","0.02")
    d=arb("26.371","0.02")
    f=arb("365.946","0.02")
    u=4*(a*c-d*f)
    v=2*b*(a-c)
    w=4*d*f-(a+c)**2-b*b
    assert w>0 and u+v+w<0 and u-v+w<0
    return (v*v-4*u*w).sqrt()/(d+f)


if __name__=="__main__":
    at_one=speed(arb(1))
    assert at_one>276 and at_one<279
    print("g=1 common speed",at_one)
    print("physical speed divided by t^4",at_one/320)
    for i in range(128):
        g=arb(15)/16+arb(2*i+1,1)/2048
        v=speed(g)
        assert 150<v and v<315
    print("150 < common speed < 315 throughout")
