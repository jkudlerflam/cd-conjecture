"""Finite checks of the tagged intervals in the blockade gas."""
from itertools import product

import numpy as np
import sympy as sp

x,r = sp.symbols("x r")
p = 3*x**3+8*x**2-8*x-32
q = r**3+r**2+5*r-3
assert sp.cancel(p.subs(x,2/r-2)+8*q/r**3) == 0
assert sp.cancel(x*(3*x+4)/4-2-2/(x+2)-(x+2)/2-p/(4*(x+2))) == 0
assert sp.expand((2-r-r**3)*r-3*(1-r)**2+(r-1)*q) == 0
u = float(sp.nsolve(p,x,1.85))
u = u*(3*u+4)/4
h = u-4


def tagged(n):
    L = 2*np.eye(n)
    for i in range(1,n):
        L[i,i-1] = L[i-1,i] = -1
    M = L@L+h*L
    if n>=2:
        M[1,1] -= 1/3
        M[-2,-2] -= 1/3
    low = np.linalg.eigvalsh(M)[0]
    assert low>0
    return M


def test(size, masks):
    def allowed(b):
        return not any(b[i] and b[i-1] for i in range(size))
    W = [b for b in product(range(2),repeat=size) if sum(b)>=2 and allowed(b)]
    index = {b:j for j,b in enumerate(W)}
    a = np.zeros((len(W),len(W)))
    c = np.zeros_like(a)
    for i,b in enumerate(W):
        occupied = [s for s,x in enumerate(b) if x]
        for s in occupied:
            a[i,i] += 2*u-2-2*b[(s+2)%size]-2*b[(s+3)%size]/3
            bits = list(b)
            bits[s] = 0
            for d in (-2,-1,1,2):
                k = (s+d)%size
                if b[k]:
                    continue
                bits[k] = 1
                if allowed(bits):
                    a[i,index[tuple(bits)]] += u if abs(d)==1 else 1
                bits[k] = 0
            dl = min((s-j)%size for j in occupied if j!=s)
            dr = min((j-s)%size for j in occupied if j!=s)
            n = dl+dr-3
            for r,amp in enumerate(masks[n][dl-2]):
                k = (s-dl+2+r)%size
                bits[k] = 1
                c[i,index[tuple(bits)]] += (-1)**(dl-2+r)*amp
                bits[k] = 0
    assert np.max(np.abs(a-c))<1e-12
    return len(W)


if __name__ == "__main__":
    matrices = {j:tagged(j) for j in range(1,21)}
    print("verified the cubic identities and tested 20 Dirichlet matrices")
    for size in range(7,15):
        print("ring", size, "configurations", test(size, matrices))
