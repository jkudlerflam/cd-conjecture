"""Finite transfer matrices against (19), using the physical ground line."""
import numpy as np
from check_roots import counting_roots, parameters


def theta(z, p):
    j = np.arange(20)
    h = 2*(-1.)**j*np.exp(-2*p*(j+.5)**2)
    t = 2*(-1.)**j*np.exp(-2*p*j**2)
    z = np.asarray(z)[..., None]
    return np.array([np.sin(z*(2*j+1)) @ h, np.cos(z*2*j) @ t-1])


def local(u, g, p):
    h0, t0 = theta(0.,p)
    h1, t1 = theta(u,p)
    h2, t2 = theta(u+g,p)
    hg, tg = theta(g,p)
    a, b, c, d = np.array([tg*t1*h2, tg*h1*t2, hg*t1*t2, hg*h1*h2])/t0
    return np.array([[a,0,0,d],[0,b,c,0],[0,c,b,0],[d,0,0,a]])


def transfer(n, u, g, p):
    # Blocks indexed by outgoing and incoming auxiliary indices.
    R = local(u,g,p).reshape(2,2,2,2).transpose(0,2,1,3)
    t = np.eye(2).reshape(2,2,1,1)
    for j in range(n):
        t = np.array([[sum(np.kron(t[k,b], R[a,k]) for k in range(2))
                       for b in range(2)] for a in range(2)])
    return t[0,0]+(-1)**n*t[1,1]


def ground(n, g, p):
    a,b,c,_ = parameters(g,p)
    dim = 1 << n
    s = np.arange(dim)
    H = np.zeros((dim,dim))
    for j in range(n):
        k = (j+1) % n
        zz = 1-2*(((s >> j) ^ (s >> k)) & 1)
        sign = -1 if n % 2 and k == 0 else 1
        H[s,s] += c*zz
        H[s,s ^ (1 << j) ^ (1 << k)] += sign*(a-b*zz)
    parity = 1 if n % 2 else (n//2) % 2
    inds = [j for j in range(dim) if bin(j).count('1') % 2 == parity]
    w, v = np.linalg.eigh(H[np.ix_(inds,inds)])
    psi = np.zeros(dim)
    psi[inds] = v[:,0]
    return psi


def trial(n, u, g, p, x):
    def q(z):
        h, t = theta(z-1j*x,p)
        return np.prod(h if n % 2 else h*t)
    def h0(z):
        return np.prod(theta(z,p))
    z = u+g/2
    return (h0(u+g)**n*q(z-g)+(-1)**n*h0(u)**n*q(z+g))/q(z)


def main():
    count = 0
    err = 0.
    for g, p in [(.7,1.3),(np.pi/2,2.), (1.96,1.1), (2.5,3.4)]:
        u = .18+.23j
        for eps in (1,-1):
            s = .38-.15j
            left = local(u,g,p) @ np.kron(theta(s,p), theta(s+eps*(u+g),p))
            right = np.prod(theta(u+g,p))*np.kron(theta(s+eps*g,p),theta(s+eps*u,p))
            assert np.linalg.norm(left-right) < 1.e-11
        for n in range(2,8):
            if n%2 and g < np.pi/2:
                continue
            x = counting_roots(n,g,p)
            psi = ground(n,g,p)
            for z in (u, -.32+.06j, .4):
                actual = transfer(n,z,g,p) @ psi
                expected = trial(n,z,g,p,x)*psi
                scale = max(np.linalg.norm(actual),abs(np.prod(theta(g,p)))**n)
                err = max(err, np.linalg.norm(actual-expected)/scale)
                count += 1
    assert err < 1.e-9
    print(f'{count} transfer actions, largest scaled residual {err:.4g}')


if __name__ == '__main__':
    main()
