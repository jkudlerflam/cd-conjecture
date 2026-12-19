"""Numerical sixth-order YX tuning from linked open clusters at p=1/64."""
import os
for name in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
from collections import defaultdict
from itertools import combinations

import numpy as np
from scipy.integrate import quad_vec

from fifth import fifth, words, pi_mass, sym, tune, Cluster


def pure(c):
    # Pure wall hops only. Stream the largest displacement shells.
    def adj(a):
        return a.conj().T

    def adjacent(s):
        for step in c.steps:
            yield tuple(i+j for i, j in zip(s, step))

    def next_shell(d):
        return sorted({s for z in d for s in adjacent(z)})

    x = {s:c.resolvent(s, c.P0) for s in c.steps}
    e2 = -c.mean(sum(adj(c.P0)@a for a in x.values()))
    norm = sum(adj(a)@a for a in x.values())
    m4 = -e2*norm
    z = {}
    for s in next_shell(x):
        q = -sum(x[k] for k in adjacent(s) if k in x)
        z[s] = c.resolvent(s, q)
        m4 -= adj(q)@z[s]
    m6 = -e2*sum(adj(a)@a for a in z.values()) - 0.5*sym(norm@m4)
    for s in next_shell(z):
        q = -sum(z[k] for k in adjacent(s) if k in z)
        if s in x:
            q += e2*x[s]
        m6 -= adj(q)@c.resolvent(s, q)
    return m6


def wick(data, cov):
    def pfaffian(w):
        if not w:
            return 1.
        return sum((-1)**(j+1)*cov[w[0], w[j]] *
                   pfaffian(w[1:j]+w[j+1:]) for j in range(1, len(w)))
    result = defaultdict(float)
    for w, val in data.items():
        for a, b in combinations(range(len(w)), 2):
            rest = w[:a]+w[a+1:b]+w[b+1:]
            i, j = w[a], w[b]
            shift = i-i%2
            result[i-shift, j-shift] += val*(-1)**(a+b-1)*pfaffian(rest)
    return result


def contractions(values):
    _, _, C, D, F, H = values
    x = (D*F-C*C-H*H)/(2*C*H)
    k0 = np.arccos(x)
    coord = np.arange(8)

    def integrand(k):
        if k < k0:
            sign = np.eye(2)
        else:
            m = -np.array([[F, H+C*np.exp(-1j*k)], [H+C*np.exp(1j*k), D]])
            b = m - np.trace(m)*np.eye(2)/2
            sign = b/np.sqrt(-np.linalg.det(b).real)
        phase = np.exp(1j*k*(coord[:, None]//2-coord[None, :]//2))
        return (1j*phase*sign[coord[:, None]%2, coord[None, :]%2]).real/np.pi

    cov, err = quad_vec(integrand, 0., np.pi, points=[k0], epsabs=1e-10, epsrel=1e-10)
    assert np.linalg.norm(cov+cov.T) < 1e-10 and err < 1e-8
    pairs = [(0,1),(1,2),(1,4),(1,3),(0,2),(0,3)]
    e = np.dot(values, [cov[i,j] for i,j in pairs])
    def energy(k):
        m = -4*np.sin(k)*np.array([[F, H+C*np.exp(-1j*k)], [H+C*np.exp(1j*k), D]])
        return -sum(abs(np.linalg.eigvalsh(m)))/(4*np.pi)
    sea, _ = quad_vec(energy, 0., np.pi, points=[k0])
    assert abs(e-sea) < 1e-6, (e,sea)
    return cov


def compute(p=1/64):
    clusters, q, g3, g4 = tune(p)
    row = defaultdict(float)
    values = 0
    for c in clusters:
        _, m4, m5 = fifth(c,p,q,g3,g4)
        values = c.extract(m4)-values
        for w, value in words(c,m5).items():
            row[w] += (1 if c.j==3 else -1)*value
    g5 = -pi_mass({w:v for w,v in row.items() if len(w)==2})
    cov = contractions(values)
    print("p q g3 g4 g5", *(f"{z:.10g}" for z in (p,q,g3,g4,g5)), flush=True)
    data = defaultdict(float)
    for c in clusters:
        m = fifth(c,p,q,g3,g4,g5)[-1]
        for w, value in words(c,m,atol=.05).items():
            data[w] += (1 if c.j==3 else -1)*value
    for c, weight in zip(clusters+[Cluster(4)], [1,-2,1]):
        m = pure(c)
        if c.j<=3:
            direct = fifth(c,0.,0.,0.,0.,0.)[-1]
            assert np.linalg.norm(m-direct) < .01
        comp = words(c,m,atol=.05)
        assert max(abs(v) for w,v in comp.items() if len(w)>2) < .01
        for w, value in comp.items():
            data[w] += weight*value
    for w,value in sorted(data.items()):
        if abs(value) > .01:
            print("sixth", w, f"{value:.5f}")
    result = wick(data,cov)
    bare = pi_mass({w:v for w,v in data.items() if len(w)==2})
    print("direct mass", f"{bare:.6f}")
    print("Wick contribution", f"{pi_mass(result)-bare:.6f}")
    print("g6*", f"{-pi_mass(result):.6f}")
    return data, cov, result


if __name__ == "__main__":
    compute()
