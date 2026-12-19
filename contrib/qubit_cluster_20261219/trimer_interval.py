"""Certified affine witnesses for open trimer parameter windows."""
from fractions import Fraction
from functools import lru_cache

from flint import arb, acb, ctx
from scipy.optimize import brentq

from trial import variational

ctx.prec = 160


def exact(t):
    return arb(t.numerator)/t.denominator


@lru_cache(None)
def threshold(u):
    t = exact(u)
    l, r = arb(0), arb(2)
    for _ in range(70):
        x = (l+r)/2
        test = x*(3*x+4)*(x+4)**2-8*t*t*(x+2)
        if test>0:
            r = x
        else:
            assert test<0
            l = x
    x = l.union(r)
    pair = -2-x-4/(x+2)-x*(3*x+4)/2
    atom = -2-t*t/4 if u<=4 else 2-2*t
    return pair, atom


def choice(u):
    # Hopping phase chosen at one parameter and kept for the entire interval.
    t = float(u)
    x = brentq(lambda z:z*(3*z+4)*(z+4)**2-8*t*t*(z+2),0,3)
    p = 2/(2+x)
    if u<1:
        j = (.5,.1,.03) if u>=.5 else (.5,.1,.03,.015,1)
        radii = [(p**a,p**b) for a in j for b in j]
    elif u<Fraction("3.4"):
        radii = [(p**a,p**b) for a,b in ((.1,.5),(.5,.1),(.5,.5))]
    else:
        k = 4.447433274-t
        grid = [.4,.54,.7,.85,.95,.98]+[1-f*k for f in (.2,.6,1,1.6)]
        if u<4:
            grid = [-.6,-.3,0,.32,.48,.65,.78,.86,.95,.985]
        radii = [(a,b) for a in grid for b in grid]
    _,c = variational(t,radii)
    value = exact(u) if u<Fraction("3.4") else arb(4)
    phase = acb(-value/4,(1-(value/4)**2).sqrt())
    terms = []
    for a,b in radii:
        phases = [(1,-1)] if u>=Fraction("3.4") else [(1,phase.conjugate()),(1,phase),(phase**2,phase)]
        for r,s in phases:
            v = c[len(terms)]
            terms.append((arb(a)*r,arb(b)*s,acb(float(v.real),float(v.imag))))
    return phase, terms


def affine(phase, terms):
    assert all(abs(z)<1 and abs(w)<1 for z,w,c in terms)
    norm, slope, offset = arb(0),arb(0),arb(0)
    for z,w,c in terms:
        iz, iw = acb(z).conjugate(), acb(w).conjugate()
        for Z,W,C in terms:
            r,s = iz*Z, iw*W
            g = c.conjugate()*C/((1-r)*(1-s))
            norm += g.real
            x,y = phase*iz,Z*iw
            slope += 2*(g*(x+y+W)).real
            offset += (g*(2*(x*x+y*y+W*W)
                          -(1-r)*(2+2*r/3)-(1-s)*(2+2*s/3))).real
    assert norm>0
    return offset/norm,slope/norm


def cover(a,b,margin,competitor="breakup",depth=0):
    assert depth<22, (a,b)
    m = (a+b)/2
    c,d = affine(*choice(m))
    def gap(u):
        pair, atom = threshold(u)
        competitor_energy = pair+atom if competitor=="breakup" else 3*pair/2
        return competitor_energy-c-d*exact(u)
    if all(gap(u)>exact(margin) for u in (a,b)):
        return [(a,b)]
    return (cover(a,m,margin,competitor,depth+1)
            +cover(m,b,margin,competitor,depth+1))


def verify(a,b,w,competitor="breakup"):
    pieces=cover(Fraction(a),Fraction(b),Fraction(w),competitor)
    assert pieces[0][0]==Fraction(a) and pieces[-1][1]==Fraction(b)
    assert all(left[1]==right[0] for left,right in zip(pieces,pieces[1:]))
    print(competitor,a,b,"strict margin",w,"intervals",len(pieces),flush=True)


if __name__=="__main__":
    verify("0.3","0.5","3e-8")
    verify("0.5","1","1e-6")
    verify("1","3.4","0.0001")
    verify("3.4","3.75","0.01")
    verify("3.75","4","0.02")
    verify("3.45","4","0.0001","per-particle")
    verify("4","4.44","0.000005","per-particle")
