"""Shorter qutrit bonds attaining the bounds in SPARSE.md."""
import certificate as w
from largest import setup
from flint import arb, acb


def correction(n):
    assert n>=2
    def integrand(t,analytic):
        r = t.exp()
        s = r-1/r
        R = (s-r*w.B)/(r*s+w.B)
        if w.C == 0:
            R *= (s-r*w.D)/(r*s+w.D)
        else:
            q = s*s+w.C
            R *= (q-r*s*w.D)/(r*q+s*w.D)
        return (r+1/r)*(1+(-1)**n*R*(-2*n*t).exp()).log(analytic=analytic)
    val = acb.integral(integrand,arb(2)**-58/n,arb(42)/(2*n-3),
                       abs_tol=1.e-15,rel_tol=1.e-15)
    assert val.is_finite() and val.imag.contains(0)
    return val.real/arb.pi()+arb(0,"1e-15")


def path(n):
    edges = [w.b]+[1]*(n-1)+[w.d]+([w.c] if w.C!=0 else [])
    m = len(edges)+1
    h = w.acb_mat(m,m)
    for i,x in enumerate(edges):
        h[i,i+1],h[i+1,i] = x,x
    return sum(abs(x.real) for x in h.eig(algorithm="rump"))/2-n*w.rate


def check(fields,scale,adj,n,limit,prices,slack):
    setup([0]+fields,scale)
    S = path(4)-correction(4)
    I = [-S-arb(adj), (w.C+(w.b-w.d)**2).sqrt()-w.rate-S]
    I.extend(correction(k) for k in range(2,limit+1))
    assert (w.spin2()-path(2)).contains(0)
    for j in (2,3,5,6,7,8,9):
        assert (path(j)-S-I[j]).contains(0)
    assert I[n]>arb(1)/(3*limit)
    print("n",n,"fields",fields,"scale",scale,"WW",adj,"zero slope",S+I[n]-w.rate)
    for price in prices:
        k=(I[n]+S-w.rate-arb(price))/(n+1)
        gaps=[(I[n]-v+(j-n)*k)/abs(j-n) if n!=j else arb(1)
              for j,v in enumerate(I)]
        print("mu",price,"slope",k,"smallest margin per displacement",min(gaps))
        assert k>slack and all(z>slack for z in gaps)


if __name__=="__main__":
    check([182,0,595],1000,0,44,300,["-0.63588","-0.63584"],arb(1)/10**7)
    check([155,0,517],1000,"0.1",62,350,["-0.705025","-0.705015"],arb(1)/10**8)
    check([2687,464,6096],10000,0,255,1250,["-0.5729330","-0.5729322"],arb(1)/10**10)
