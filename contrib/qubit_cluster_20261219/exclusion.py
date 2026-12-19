"""Finite checks of the resonant form and point capacity estimates."""
import numpy as np

from contact import d1, d2, h, r


def check(n):
    m = n+1
    omega = np.cumsum(np.r_[d1,d2*r**np.arange(n-1)])
    w = omega*omega[::-1]
    grad = np.diff(np.eye(n),axis=0)
    neumann = grad.T@grad
    d = neumann.copy()
    d[0,0] += 1
    d[-1,-1] += 1
    a = d@d+h*d
    if n>=2:
        a[1,1] -= 1/3
        a[-2,-2] -= 1/3
    form = w[:,None]*a*w[None,:]
    lower = np.linalg.eigvalsh(form-0.001*neumann)[0]
    upper = np.linalg.eigvalsh(50*(neumann+r**m*np.eye(n))-form)[0]
    assert min(lower,upper)>-1e-11, (m,lower,upper)


def square(q):
    v = np.arange(q)
    lam = 4*np.sin(np.pi*v/(2*q))**2
    factor = 2*np.cos(np.pi*v/(2*q))**2/q
    factor[0] = 1/q
    sums = lam[:,None]+lam[None,:]
    sums[0,0] = np.inf
    value = ((factor[:,None]*factor[None,:])/sums).sum()
    assert 0.4<value/np.log(q)<1.2
    print(q, "corner Green function divided by log q", round(value/np.log(q),6))


if __name__ == "__main__":
    for n in range(1,161):
        check(n)
    print("two matrix comparisons passed at lengths 1 to 160 with tolerance 1e-11")
    for q in (4,16,64,256,1024):
        square(q)
