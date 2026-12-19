"""Direct physical qubit checks independent of the Arb integration."""
from itertools import product
from functools import reduce
import numpy as np

X = np.array([[0,1],[1,0]],float)
Z = np.diag([1.,-1.])
Y = 1j*X@Z
eye = np.eye(2)
a,b,c,d = .037,.317,.021,.562


def physical(n):
    left = np.kron(a*X+b*Z,np.eye(2**(n-1)))
    right = np.kron(np.eye(2**(n-1)),c*Y-d*Z)
    h = left+right
    for j in range(n-1):
        h += reduce(np.kron,[np.eye(2**j),X,Y,np.eye(2**(n-2-j))])
    return np.linalg.eigvalsh(h)


def frequencies(n):
    t = np.diag([a,b]+[1.]*(n-1)+[d,c],1)
    return np.linalg.eigvalsh(t+t.T)[-((n+4)//2):]


if __name__ == "__main__":
    for n in range(1,10):
        e = physical(n)
        if n < 3:
            print(n,"S %.12f"%(-e[0]-2*n/np.pi))
            continue
        f = frequencies(n)
        pred = np.array(list(product([1.,-1.],repeat=len(f))))@f
        k = 2**(n-len(f))
        diff = np.max(abs(e-np.repeat(np.sort(pred),k)))
        assert diff < 1.e-11
        print(n,"multiplicity",k,"error %.3g"%diff)
    mu = -.57358
    n = 1028
    f = frequencies(n)
    en = (mu-f.sum())/(n+1)
    assert en < -2/np.pi
    print(n,"active gap %.8g"%(2*f[0]),"bits",n-len(f))
    print("mu %.8f density %.14f margin %.9g"%(mu,en,-2/np.pi-en))
