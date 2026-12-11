"""Search a period-4 locus: X4(x)=0 for all x, X3(x)=0 for x = 0 mod 4 only, all gap-2 penalties
|a_x - b_{x+1}|^2/2 = 2 (orders 1-2 on P as on the default branch).  Then run the ε^6 analysis at L=16
(by importing stagger_loophole's analysis through a small wrapper)."""
import sys, numpy as np
from scipy.optimize import least_squares
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from adv_core import pipeline, sites, popcount

Pp = 4
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
S = [0]


def unpack(z):
    c = z[:3*Pp] + 1j*z[3*Pp:]
    return c[:Pp], c[Pp:2*Pp], c[2*Pp:]


def eqs(z):
    a, b, p = unpack(z)
    r = []
    for x in range(Pp):
        j = lambda k: (x+k) % Pp
        y = (p[j(1)] - a[x]*a[j(1)])/(a[x]-b[j(1)])
        yp = -(p[j(2)] - b[j(2)]*b[j(3)])/(a[j(2)]-b[j(3)])
        r.append(y - yp)
        if x in S:
            r.append(p[j(1)] - a[x]*a[j(1)] - b[j(1)]*b[j(2)] + a[x]*b[j(2)])
        r.append(abs(a[x]-b[j(1)])**2 - 4)
    r.append(a[0] - 1.)     # fix gauge/scale partially
    r = np.array(r, complex)
    return np.concatenate([r.real, r.imag])


best = None
for _ in range(50):
    z0 = rng.normal(size=6*Pp)
    sol = least_squares(eqs, z0, xtol=1e-15, ftol=1e-15, gtol=1e-15)
    if best is None or sol.cost < best.cost:
        best = sol
    if sol.cost < 1e-26:
        break
a, b, p = unpack(best.x)
print('residual cost', best.cost)
print('a', np.round(a, 6)); print('b', np.round(b, 6)); print('p', np.round(p, 6))
X3 = [p[(x+1) % Pp] - a[x]*a[(x+1) % Pp] - b[(x+1) % Pp]*b[(x+2) % Pp] + a[x]*b[(x+2) % Pp] for x in range(Pp)]
print('|X3(x)| x=0..3:', np.round(np.abs(X3), 6))
L = 16
J1 = [dict(a=a[j % Pp], b=b[j % Pp]) for j in range(L)]
J2 = [dict(p=p[j % Pp]) for j in range(L)]
info = pipeline(L, [dict(v=1.), J1, J2], P=Pp, upto=6)
print('ord3|P2', info['order3_on_P2'], 'ord4 min eig', info['order4_min_eig'], 'dim P2', len(info['P2']), 'dim P4', len(info['P4']))
st4 = info['P4']; K6 = info['K6']; K5 = info['K5']
print('max|K5|', np.abs(K5).max())
idx = {int(x): i for i, x in enumerate(st4)}
one = [int(x) for x in st4 if bin(int(x)).count('1') == 1]
hops = {}
for x in one:
    for y in one:
        v = K6[idx[y], idx[x]]
        if x != y and abs(v) > 1e-9:
            s0 = sites(x, L)[0]; s1 = sites(y, L)[0]; r = (s1 - s0) % L; r = r if r <= L//2 else r-L
            hops[(s0 % Pp, r)] = complex(np.round(v, 8))
print('one-body eps^6 hops after NN counterterm (start site mod 4, range):', hops)
N = popcount(st4); corr = 0
for i, x in enumerate(st4):
    for j, y in enumerate(st4):
        if i != j and N[i] == N[j] and abs(K6[j, i]) > 1e-9 and len(set(sites(x, L)) - set(sites(y, L))) > 1:
            corr += 1
print('correlated moves at eps^6:', corr)
