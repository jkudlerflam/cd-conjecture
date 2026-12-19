"""All four central states in the reverse-swap coefficient."""
from fractions import Fraction as F
from opposite import np, I, X, Y, kron, product, analytic


def costs(t,m):
    a=1-t*t
    return (m*t*t/(4*((m+1)**2-t*t)*(m+a)),
            t*t*(2*m+a)/(4*a*(m+a)))


def check(t,m,theta,q):
    def S(x):
        return np.cos(x)*X+np.sin(x)*Y
    V=np.eye(4)[:,[0,3]]
    Q=np.diag(np.exp(-.5j*q*np.array([1,-1])))
    R=kron(Q,I)@V
    A=R@(I+t*X)@R.conj().T
    P=(np.eye(4)+kron(X,S(theta+q)))/2
    H=kron(A,I,I)+kron(I,m*P,I)+kron(I,I,A)
    assert np.linalg.eigvalsh(H)[0]>0
    T=-np.linalg.inv(H).reshape(2,4,2,2,4,2)
    C=np.einsum('abcijk,ia,kc->bj',T,S(q),S(-theta))/4
    p,n=costs(t,m)
    expected=p*P+n*(np.eye(4)-P)
    error=np.linalg.norm(C-expected)
    assert error<2.e-12
    return error


if __name__=="__main__":
    for t,m in product((F(-3,4),F(1,5),F(1,2),F(3,4)),(F(1,5),F(1),F(8))):
        p,n=costs(t,m)
        a=lambda x,y:(1/(x+y)+(x+y+2*m)/(4*x*y+2*m*(x+y)))
        assert p==-analytic(t,m)
        assert n==sum(x*y*a(1+t*x,1+t*y)/4 for x,y in product((-1,1),repeat=2))
        assert n>p>0
    print("positive-cost and allowed coefficients",*costs(F(1,2),F(1)))
    errors=[check(t,m,x,y) for t,m,x,y in product(
        (-.75,0.,.2,.5,.75),(.2,1.,2.5,8.),(0.,np.pi/4,.31),(-.3,0.,.6))]
    print(len(errors),"full four-state partial traces within 2e-12")
