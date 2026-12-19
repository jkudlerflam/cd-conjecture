"""Exact series proof of the threshold trial sign at weak hopping."""
from flint import ctx, fmpq, fmpq_series
from math import comb


def waves(w):
    p = 1/(1-2*w*w)
    a = ((1-3*w*w)*p).sqrt()
    U = 4*w*(1-w*w)*a
    T = (1+U*U/16).sqrt()+U/4
    c = 2*w*a
    d = c/(1-p/3)
    l = (p+c*c/4).sqrt()
    L, M = c/2+l, c/2-l
    A = (d-M)/(2*l)
    b = p.sqrt()
    D = 1+U+U*U/2
    t = 1-9*(1+5*U*U)*U**4/1024
    rows = [(t,L,A),(t,M,1-A),(-T*L,t*T,D*A),(-T*M,t*T,D*(1-A)),
            (b,-b*(T-U/2),-fmpq(1,2)+U/4-5*U*U/32),
            (b,b*T,-1-U/2-7*U*U/32),
            (-b*T*T,b*T,-fmpq(1,2)-3*U/4-21*U*U/32)]
    return rows, T, U


def numerator(w,velocity=False):
    rows,T,U = waves(w)
    bars,B,_ = waves(-w)
    x = -4*w*w
    energy = -2+U*U/4-2-x-4/(2+x)-x*(3*x+4)/2
    num,den,norm = 0,1,0
    for z,q,h in bars:
        for Z,W,H in rows:
            r,s = z*Z,q*W
            shifts = [T*z,-Z*q,W,-B*Z,W*z,-q]
            val = -energy+sum(f*(U-f) for f in shifts)
            val -= (1-r)*(2+2*r/3)+(1-s)*(2+2*s/3)
            if velocity:
                # Tilt derivative on the conjugate wave, plus the atomic speed.
                val = 2*(1+U*U/16).sqrt()+sum(shifts[3:])-sum(shifts[:3])
            divisor = (1-r)*(1-s)
            num = num*divisor+den*h*H*val
            norm = norm*divisor+den*h*H
            den *= divisor
    return num,norm,U


def verify(M):
    ctx.cap = M
    w = fmpq_series([0,1])
    assert w[1]==1 and w.prec==M
    n,d,U = numerator(w)
    assert n.prec>=M and d.prec>=M
    assert all(n[i]==0 and d[i]==0 for i in range(1,M,2))
    k = next(i for i in range(M) if n[i])
    j = next(i for i in range(M) if d[i])
    ratio = n[k]/(4**8*d[j])
    print("orders",k,j,"leading coefficient of trial excess in u",ratio)
    assert (k,j)==(134,126) and ratio==-fmpq(81,131072)
    v = fmpq(3,40)
    f = n+U**8*d/10000
    assert f.prec>=M and all(f[i]==0 for i in range(k))
    a = [f[i]*(-1)**(i//2)*v**(i-k) for i in range(k,M,2)]
    m = len(a)-1
    b = [sum(a[i]*comb(m-i,r-i) for i in range(r+1))/comb(m,r)
         for r in range(m+1)]
    assert 49*4**2*201*25**48<10**74
    tail = 10**74*(5*v)**M/(1-5*v)/v**k
    print("series cut",M,"Bernstein degree",m)
    print("largest coefficient",float(max(b)),"tail bound",float(tail))
    assert max(b)<-2*10**22 and tail<fmpq(3,10**14)


if __name__ == "__main__":
    verify(560)
