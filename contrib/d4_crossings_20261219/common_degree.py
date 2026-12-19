"""Check the sharp degree bound and common velocities by exact polynomials."""
from math import prod
from flint import fmpz_poly, fmpq_poly, fmpq, arb, arb_mat, ctx
from radii import CASES
from cross import transfer
from speeds import interpolate
from math import comb


def recover(n):
    data=CASES[n][0]
    B,_=transfer(n,data[:4],*data[4:])
    S=(B+B.transpose())/2
    A=(B-B.transpose())/2
    # t=i(1+z)/(1-z) parametrizes the determinant by real z.
    m=n//2
    xs=[-arb((1-z)**2)/(4*z) for z in range(1,m+2)]
    coeffs=[(B+B.transpose()*z).charpoly() for z in range(1,m+2)]
    def poly(col,k):
        V=arb_mat([[x**i for i in range(k)] for x in xs[:k]])
        Y=V.solve(arb_mat([[col(i)] for i in range(k)]))
        return [Y[j,0] for j in range(k)]
    Q=poly(lambda i:coeffs[i][0]/(4*(i+1))**m,m+1)
    D=poly(lambda i:-coeffs[i][1]/((4*(i+1))**(m-1)*(2+i)),m)
    assert (Q[-1]-(-1)**m*B.det()).contains(0)
    assert Q[0].overlaps(S.det())
    assert sum(Q).overlaps((-1)**m*A.det())
    # Independent interpolation in tangent using complex Hermitian matrices.
    from flint import acb_mat
    ps=[(acb_mat(S*i)+acb_mat(A)*1j).charpoly() for i in range(n+1)]
    for k,sign,out in ((0,1,Q),(1,-1,D)):
        g=interpolate([sign*p[k].real for p in ps])
        for j,v in enumerate(out):
            # x^a (1-x)^b with a+b=len(out)-1
            val=0
            for b in range(len(out)):
                a=len(out)-1-b
                if j>=a:
                    val+=comb(b,j-a)*(-1)**(j-a)*g[2*b+k]
            assert (v-val).contains(0)
    print("n",n,"D/D0",*[v.str(10) for v in [z/D[0] for z in D]])


def sharp(m):
    # Monic even or odd base with roots at paired integers and zero if odd.
    t=fmpq_poly([0,1])
    base=prod(t*t-i*i for i in range(1,1+m//2))*t**(m%2)
    p=base+fmpq(1,100)*t**(1-m%2)
    for j in range(-(m//2),m//2+1):
        if j or m%2:
            assert p(j-fmpq(1,4))*p(j+fmpq(1,4))<0
    # P(t)=E(t^2)+t O(t^2).  H/Q=sum r_i/(x-r_i^2).
    # (P'/P(t)+P'/P(-t))/2 gives the odd power sums' generating function.
    even=fmpq_poly([p[i] for i in range(0,m+1,2)])
    odd=fmpq_poly([p[i] for i in range(1,m+1,2)])
    Q=even**2-t*odd**2
    H=even*(odd+2*t*odd.derivative())-2*t*odd*even.derivative()
    assert Q.degree()==m and H.degree()==m//2
    assert (H**2-t*Q.derivative()**2)%Q==0
    assert Q.gcd(Q.derivative()).degree()==0


if __name__=="__main__":
    for m in range(1,25):
        sharp(m)
    print("24 sharp degree and speed identities checked over the rationals")
    ctx.prec=1024
    for n in (4,6,8):
        recover(n)
