"""Enclose the trimer form curvature near the pair threshold."""
from flint import arb, arb_series, ctx

ctx.prec = 160
xc = arb("1.85808193001595843148 +/- 1e-20")


def hopping(x):
    return ((x*(3*x+4)*(x+4)**2)/(8*(x+2))).sqrt()


def form(u, energy, n, a, A, b, B, v):
    return 2*n*v - u*(2*n*(a+A)+2*a*A) + 2*n*(b+B)+2*b*B - energy*n*n


def gap(x):
    u = hopping(x)
    target = 3*(-2-x-4/(2+x)-x*(3*x+4)/2)/2
    y = (xc+3*x)/4
    p = 2/(y+2)
    c = hopping(y)*p/(1+p)
    d = c/(1-p/3)
    # Inverse norm, nearest overlap and second overlap.
    inv = (1-p*p-c*c+2*p*c*c/(1+p))/(1+d*d-c*c-2*p*c*(d-c)/(1+p))
    R = (c+(d-c)*inv)/(1+p)
    S = c*R-p
    V = (-2-2*d*d/3)*inv
    base = form(u,target,1,R,R,S,S,V)
    t, h = arb(4)/5, arb(11)/20
    n = (1+t*(d-c))/(1-c*t+p*t*t)
    f = (d-p*t)/(1-c*t+p*t*t)
    mixed = form(u,target,n,n*t,f,n*t*t,c*f-p*n,-2-2*d*t/3)
    m = 1/(1-t*t)
    corner = form(u,target,m,m*t,m*t,m*t*t,m*t*t,-2-2*t*t/3)
    return -base+inv*inv*(2*h*mixed-h*h*corner)


if __name__ == "__main__":
    def poly(x):
        return 3*x**3+8*x**2-8*x-32
    assert poly(xc.lower())<0 and poly(xc.upper())>0
    l,r = arb(1854)/1000, arb(18581)/10000
    assert hopping(l)<arb("4.44")<hopping(xc) and xc<r
    test = gap(arb_series([xc,1],3))
    assert test[0].contains(0) and test[1].contains(0)
    n = 16384
    bounds = []
    for i in range(n):
        x = l+(r-l)*arb(2*i+1,1)/(2*n)
        a = arb_series([x,1],3)
        bounds.append(2*gap(a)[2])
    print("subintervals", n, "extrema rounded for display",
          min(float(v.lower()) for v in bounds),max(float(v.upper()) for v in bounds))
    assert all(v>arb("0.02") for v in bounds)
