"""All-momentum dimer threshold check for a tilted hop."""
from flint import arb, ctx

ctx.prec = 140


def root(t,h,B):
    # Enclose D from monotone implicit equation by safeguarded interval Newton.
    T = 4+8*t*t+4*h
    C = (B**2).intersection(arb(2,2))
    def value(d):
        return d+C/d+(d-2)*(3*d-2)/2-T
    d = arb(4,2)
    for _ in range(12):
        lower = max(arb(2),d.lower())
        upper = min(arb(6),d.upper())
        d = lower.union(upper)
        m = (lower+upper)/2
        grad = (3*lower-3-C.upper()/lower**2).union(3*upper-3-C.lower()/upper**2)
        assert grad>0
        d = d.intersection(m-value(m)/grad)
    return d


def gap(t,h,s):
    # Positive if the chosen direction is safe. s is the half-momentum sine.
    q = (1-s**2).nonnegative_part().sqrt()
    B = 2-4*s**2
    d = root(t,h,B)
    diff = (8+2*h)*(t-q)**2+2*h*((1-t*t).sqrt()-s)**2
    return (diff.nonnegative_part().sqrt()
            +((d-2)*(3*d-2)/2).nonnegative_part().sqrt()-(d+B)/d.sqrt())


def cover(t,h,l=arb(0),r=arb(1),depth=0):
    if depth>=50:
        raise ValueError((t,h,l,r))
    g = gap(t,h,l.union(r))
    if g>0:
        return 1
    m = (l+r)/2
    return cover(t,h,l,m,depth+1)+cover(t,h,m,r,depth+1)


def bracket(t,a,b,s):
    x = arb(t)
    assert gap(x,arb(a),arb(s))<0
    cells = cover(x,arb(b))
    print(t, "onset between",a,b,"sine intervals",cells)


if __name__ == "__main__":
    bracket("0.25","0.00522937","0.00522938","0.0003993")
    bracket("0.60","0.06690308","0.06690309","0.018888")
