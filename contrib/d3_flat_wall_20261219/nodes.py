"""Certify binary64 input enclosures and the common error budget in CAP.md."""
from flint import arb, ctx
import struct
import sys

ctx.prec = 160
sparse = '--sparse' in sys.argv
J0, J1 = -235, (235 if sparse else 80)
POWERS = 13


def binary(x):
    if x < arb("1e-160"):
        return "0"
    v = float(x)
    assert abs(arb(v)-x) < arb("4e-16")*x
    return struct.unpack('>Q',struct.pack('>d',v))[0]


def main():
    two = arb(2)
    h = two.log()/5
    unit = h/arb.pi()
    assert arb(".04412") < unit < arb(".04413")
    floor = two**-40
    # The error increases with E, maximized at gap 3, or 2 for sparse.
    eps = arb(0)
    for j in range(J0,J1+1):
        s = (j*h).exp()
        r = s/2+(1+s*s/4).sqrt()
        powtab = [r**(-2*(1<<i)) for i in range(POWERS)]
        print(*(binary(x) for x in [s,r]+powtab))
        E = powtab[0 if sparse else 1]
        dy = arb("1e-13")*E+arb("1e-150")
        gap = 1-E
        assert floor < gap-dy or floor > gap-dy
        assert floor < gap or floor > gap
        den = max(floor,gap-dy)
        D = dy/den+max(arb(0),(floor/gap).log())
        eps += s*(D+arb("1e-12")*(E+dy-gap.log()+D))
    assert eps < arb("8e-11") if sparse else eps < arb("4e-11")
    # Omitted tails in the *unscaled* sum.
    q = (-h).exp()
    first = ((J0-1)*h).exp()
    tiny = first*((two/first).log()/(1-q)+h*q/(1-q)**2)
    power = 1 if sparse else 3
    large = 2*((-power*(J1+1))*h).exp()/(1-q**power)
    assert tiny + large < arb("3e-12")
    strip = 8/((arb.pi()**2/(2*h)).exp()-1)/unit
    assert strip < arb("1e-13")
    print("certified",float(eps),float(tiny+large),float(strip))


if __name__=="__main__":
    main()
