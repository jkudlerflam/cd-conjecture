"""Cubic unfolding at the lower endpoint using the unmodified bond (1)."""
from region import root, q2, c, d, f, h
from fifth_bounds import Refined, arb, compute, mass


def cubic():
    p = root(1)
    u = p*p
    q = q2(u).sqrt()
    m3, m4, sx, m5, dy = compute((Refined(2), Refined(3)),p,q)
    g3 = -m3[0,1]
    g4 = m4[1,4]-m4[0,1]+g3*(sx[0,1]-sx[1,4])
    co = {w:m5[w]-g4*sx[w]+g3*dy[w] for w in m5}
    for w in sorted(co):
        print(w, co[w].str(18))
    D, F, H = d*p*q, f*p*q, h(u)
    def vel(a):
        return sum(v*(j//2) for (i,j),v in co.items() if i==a and j%2==i)
    m = 2*sum((-1)**i*v for (i,j),v in co.items() if (i+j)%2)
    z = sum(v*(j//2) for (i,j),v in co.items() if (i+j)%2)
    a = -16*c*H
    b = 16*(F*vel(1)+D*vel(0)-(H+c)*z)-8*c*m
    v = -4*(D+F)
    for name,val in zip(("mass","pi mass","a","b","v"),(m,2*mass(co),a,b,v)):
        print(name,val.str(18))
    disc = b*b-4*a*m*m
    print("discriminant", disc.str(15))
    assert 44864<m and m<44865 and -106336<2*mass(co) and 2*mass(co)<-106335
    assert a>0 and b>0 and disc>0 and v>0
    speed = 2*disc.sqrt()/v
    assert 1884563<speed and speed<1884564
    for s,lo in ((-1,2),(1,401)):
        x = ((b+s*disc.sqrt())/(2*a)).sqrt()
        assert lo<x and x<lo+1
        print("root and absolute slope", x.str(16), speed.str(16))


if __name__ == "__main__":
    cubic()
