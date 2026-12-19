"""Exact local expansions at the weak tilted pair threshold."""
from flint import fmpq, fmpq_series, ctx
from weak import numerator


def trial():
    ctx.cap = 144
    w = fmpq_series([0,1])
    n,d,_ = numerator(w,velocity=True)
    assert all(d[i]==0 for i in range(126)) and d[126]
    assert all(n[i]==0 for i in range(132)) and n[133]==0
    print("trial velocity correction at v^6", -n[132]/d[126])
    assert -n[132]/d[126]==fmpq(9,2)


def check():
    ctx.cap = 14
    v = fmpq_series([0,1])
    a = 4*v*(1+v*v)*((1+3*v*v)/(1+2*v*v)).sqrt()
    S = (1-a*a/16).sqrt()
    x = 4*v*v
    d = 2+x
    T0 = d+4/d+x*(3*x+4)/2
    b = (T0-4-a*a/2)/(4*S)
    print("reference tilt",b)
    t = a/4-v**5/2
    T = 4+a*a/2-8*(t-a/4)**2+4*b*(1-t*t).sqrt()
    s = v**5/2
    q = (1-s*s).sqrt()
    B = 2-4*s*s
    for _ in range(3):
        f = d+B*B/d+(d-2)*(3*d-2)/2-T
        d -= f/(3*d-3-B*B/d**2)
    G = (d-2)*(3*d-2)/2*(d+B)**2/d
    diff = G-4*(a*q+b*s)**2
    print("pair test at reference tilt",diff)
    assert diff.prec==14 and diff[12]==-96
    assert all(diff[i]==0 for i in range(14) if i!=12)
    assert b[4]==2 and b[6]==-5 and b[8]==fmpq(27,4)


if __name__ == "__main__":
    trial()
    check()
