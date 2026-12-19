"""Thermodynamic coefficients and direct full-spin quadratic-response checks."""
import math
import numpy as np
from scipy.integrate import quad
from square import I, X, Y, Z
from functools import reduce

pi = math.pi
s = 2/pi


def kernel(v):
    c = math.cos(v/2)
    if c < 1.e-3:
        return c*c*(1/3+c*c*(1/5+c*c/7))/pi
    return (-math.log(math.tan(v/4))/c-1)/pi


def coefficients():
    cases = [
        ("outer", 0, lambda v: s*(pi-v-math.sin(v))),
        ("zero", s, lambda v: s*(v-math.sin(v))),
        ("dimer", .5, lambda v: .5),
    ]
    for name,d,weight in cases:
        alt = d*d/pi*(math.log(4/d)-.5) if d else 0.
        fl = quad(lambda v: kernel(v)*weight(v)/pi, 0, pi,
                  epsabs=1.e-14,epsrel=1.e-13)[0]
        if name == "dimer":
            assert abs(fl-.25+1/(2*pi)) < 1.e-13
        print(f"{name:6s} alt {alt:.12f}  fl {fl:.12f}  total {alt+fl:.12f}")


def grid(L):
    k = np.arange(1,L,2)*pi/L
    i,j = np.triu_indices(L//2,1)
    q = i+j+1
    num = 4*abs(np.exp(-1j*k[i])-np.exp(-1j*k[j]))**2
    eps = 4*(np.sin(k[i])+np.sin(k[j]))
    D = np.bincount(q,num/eps,minlength=L)/L
    S = np.bincount(q,num,minlength=L)/L
    return D,S


def spin_test(L):
    def majoranas(op):
        return [reduce(np.kron,[Z]*j+[op]+[I]*(L-j-1)) for j in range(L)]
    x,y = majoranas(X),majoranas(Y)
    A = [-1j*y[i]@y[i+1] for i in range(L-1)] + [1j*y[-1]@y[0]]
    B = [1j*x[i]@x[i+1] for i in range(L-1)] + [-1j*x[-1]@x[0]]
    h = sum(A)
    vals,U = np.linalg.eigh(h)
    energy = vals-vals[0]
    use = energy>1.e-9
    D,_ = grid(L)
    for a,z in [(1.,0.),(0.,s),(1.,1.),(.43,.21)]:
        hs = sum((a-z*(-1)**j)*b for j,b in enumerate(B))
        eig,vecs = np.linalg.eigh(h+hs)
        assert eig[1]-eig[0]>1.e-8
        gs = vecs[:,0]
        centered = np.array([b@gs-np.vdot(gs,b@gs)*gs for b in B])
        direct = U.conj().T @ sum(term@v for term,v in zip(A,centered))
        fm = np.fft.fft(centered,axis=0)/L
        w = np.sum(abs(fm)**2,axis=1)
        gain = sum(abs(direct[use])**2/energy[use])
        assert abs(gain/L-D@w)<1.e-12
    print("L",L,"all four connected full-spin spectral sums agree")


def high_grid(L, m):
    # Denominator without the small high-mode shift, as in (45).
    k = np.arange(1,L,2)*pi/L
    k = k[k<pi/2]
    return np.sum((2/L)*np.cos(k[k>=m])**2/np.sin(k[k>=m]))


def cut_test():
    # At q=pi the summand is 16 cos^2(k)/(8 sin k).
    M = 32
    p = 2.**-14
    m = M*p
    target = (math.log(1/math.tan(m/2))-math.cos(m))/pi
    high = high_grid(2**21,m)
    assert abs(high-target)<.0004
    print("D_high(pi) grid and integral", f"{high:.8f} {target:.8f}")
    for d in (s,.5):
        alt = d*d/pi*(math.log(4/d)-.5)
        for M in (10,100,1000):
            low = (M*d*d/(math.hypot(M,d)+M)+d*d*math.asinh(M/d))/pi
            high = d*d/pi*(math.log(2/M)-1)
            assert abs(low+high-alt)<.01/M**2
        print("M=1000 combined term and limit",f"{low+high:.10f} {alt:.10f}")


if __name__ == "__main__":
    coefficients()
    for length in (4,8):
        spin_test(length)
    print("L     outer           zero           dimer")
    for length in (32,128,512,2048):
        D,S = grid(length)
        print(length,*(f"{v:.10f}" for v in
              (D@S/length, D@np.roll(S,length//2)/length, .5*D.mean())))
    cut_test()
