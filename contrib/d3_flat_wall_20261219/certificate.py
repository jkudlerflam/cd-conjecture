"""Certified gap comparisons for the static qutrit wall, using Arb balls."""
from flint import arb, acb, acb_mat, ctx

ctx.prec = 90
a,b,c,d = (arb(i)/1000 for i in (37,317,21,562))
A,B,C,D = a*a,b*b,c*c,d*d
limit = 5000
rate = arb(2)/arb.pi()


def correction(n):
    """I_n from (5), with both integration cutoffs included in the ball."""
    def integrand(t,analytic):
        r = t.exp()
        s = r-1/r
        if A == C == 0:
            R = ((s-r*B)/(r*s+B))*((s-r*D)/(r*s+D))
        else:
            p,q = s*s+A,s*s+C
            R = ((p-r*s*B)/(r*p+s*B))*((q-r*s*D)/(r*q+s*D))
        return (r+1/r)*(1+(-1)**n*R*(-2*n*t).exp()).log(analytic=analytic)

    assert n >= 3
    value = acb.integral(integrand,arb(2)**-58/n,arb(20)/(n-1),
                         abs_tol=1.e-15,rel_tol=1.e-15)
    assert value.is_finite() and value.imag.contains(0)
    return value.real/arb.pi()+arb(0,"1e-15")


def spin2():
    # Rotate X and Y to the diagonal axis at their respective ends.
    s = acb_mat(4,4)
    for i in range(4):
        x,y = (-1)**(i//2),(-1)**(i%2)
        s[i,i] = x*y+a*x+c*y
        s[i,i^2],s[i,i^1] = b,d
    ev = s.eig(algorithm="rump")
    return max(-x.real for x in ev)-2*rate


def path(n):
    h = acb_mat(n+4,n+4)
    for j,v in enumerate([a,b]+[1]*(n-1)+[d,c]):
        h[j,j+1],h[j+1,j] = v,v
    ev = h.eig(algorithm="rump")
    return sum(abs(x.real) for x in ev)/2-n*rate


def verify():
    I = [None]*3+[correction(n) for n in range(3,limit+1)]
    surface = path(4)-I[4]
    for n in (3,5,6,7,8,9,10,20):
        assert (path(n)-surface-I[n]).contains(0)
    short = [0,(A+C+(b-d)**2).sqrt()-rate,spin2()]
    I[:3] = [x-surface for x in short]
    print("surface",surface)
    print("S(0..2)",*short)
    print("max radius including cutoffs",max(float(x.rad()) for x in I))
    slack = arb(2)/10**11
    for n in range(840,1049,2):
        slope = (I[n+2]-I[n-2])/4
        price = surface+I[n]-rate-(n+1)*slope
        assert slope-slack > slack
        assert I[n] > arb(1)/(3*limit)
        # Subtract two times slack, once for the window and once for defects.
        for m,J in enumerate(I):
            if m != n:
                assert I[n]-J+(m-n)*slope > 2*slack*abs(m-n), (n,m)
        if n in (840,900,1000,1028,1048):
            print("n",n,"bits",n//2-2,"I",I[n],"slope",slope)
            print("price",price,"half-width",slack*(n+1))
    print("105 target lengths, comparisons through",limit,"OK")


if __name__ == "__main__":
    verify()
