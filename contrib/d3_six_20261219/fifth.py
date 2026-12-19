"""Fifth-order positive-overlap effective matrices on the six-mode qutrit."""
from collections import defaultdict
from itertools import combinations
from functools import reduce

import numpy as np

from series import Cluster


def sym(b):
    return b+b.conj().T


def fifth(c, p, q, g3, g4, g5=None):
    # Subtract e1,t and e2,t^2. The trial columns are P-t X-t^2 Z.
    v, o = c.P0, c.zero
    g2 = -p*p
    e1 = c.mean(v.conj().T @ (p*c.Z*v+q*c.bit(o, v)))

    def u(s, x):
        return (p*c.Z-e1)*x+q*c.bit(s, x)

    def y(s, x):
        return c.bit(s, x, True)

    def apply_u(data):
        out = {}
        for s, f in data.items():
            out[s] = out.get(s, 0) + u(s, f)
            for k in c.steps:
                z = tuple(a+b for a, b in zip(s, k))
                out[z] = out.get(z, 0)+f
        return out

    def inner(a, b):
        return sum(x.conj().T @ b[s] for s, x in a.items() if s in b)

    first = apply_u({o:v})
    x = {s:c.resolvent(s, f) for s, f in first.items()}
    yv = y(o, v)
    yproj = v.conj().T @ yv
    m2 = g2*yproj-inner(first, x)
    e2 = c.mean(m2)
    assert np.linalg.norm(m2-e2*np.eye(len(m2))) < 1e-8
    ux = apply_u(x)
    sxy = sym(x[o].conj().T @ yv)
    m3 = g3*yproj-g2*sxy+inner(x, ux)
    source = {s:-f for s, f in ux.items()}
    source[o] += g2*yv-e2*v
    z = {s:c.resolvent(s, f) for s, f in source.items()}
    yx = {s:y(s, f) for s, f in x.items()}
    gx = {s:g2*yx[s]-e2*f for s, f in x.items()}
    m4 = g4*yproj-g3*sxy+inner(x, gx)-inner(source, z)
    m5 = (-g4*sxy-g3*sym(z[o].conj().T @ yv)+g3*inner(x, yx)
          +sym(inner(gx, z))+inner(z, apply_u(z))-0.5*sym(inner(x, x) @ m3))
    if g5 is None:
        return m3, m4, m5
    q3 = {s:-f for s,f in apply_u(z).items()}
    for s, f in gx.items():
        q3[s] -= f
    q3[o] += g3*yv
    m6 = (-g5*sxy+g4*(inner(x, yx)-sym(z[o].conj().T @ yv))
          +g3*sym(inner(yx,z))
          +sum(f.conj().T @ (g2*y(s, f)-e2*f) for s,f in z.items())
          -sum(f.conj().T @ c.resolvent(s, f) for s,f in q3.items())
          -0.5*sym(inner(x, x)@m4)-0.5*sym(sym(inner(x,z))@m3))
    return m3, m4, m5, m6


def words(c, matrix, atol=3e-5):
    # Word i^m gamma_1 ... gamma_2m, canonicalized by cell translation.
    out = defaultdict(float)
    rest = matrix - np.eye(len(matrix))*c.mean(matrix)
    for m in range(1, c.j+1):
        for indices in combinations(range(2*c.j), 2*m):
            word = (1j)**m * reduce(np.matmul, (c.ops[i] for i in indices))
            value = c.mean(matrix @ word)
            rest -= value*word
            shift = (indices[0]//2)*2
            out[tuple(i-shift for i in indices)] += value
    assert np.linalg.norm(rest) < atol, np.linalg.norm(rest)
    return out


def pi_mass(data):
    return sum(c*(-1)**(b//2+a) for (a,b), c in data.items() if (a+b)%2)


def tune(p):
    clusters = [Cluster(j) for j in (2,3)]

    def inf(q, g3=0, g4=0):
        return (clusters[1].series(p, q, -p*p, g3, g4) -
                clusters[0].series(p, q, -p*p, g3, g4))

    a, b = (inf(q)[-1] for q in [0., 1.])
    x, y = a[1]-a[5], b[1]-b[5]
    q = np.sqrt(-x/(y-x))
    g3 = -inf(q)[1,0]
    g4 = np.diff(inf(q, g3)[-1,[0,2]])[0]
    return clusters, q, g3, g4


def solve(p, verbose=True):
    clusters, q, g3, g4 = tune(p)
    data = defaultdict(float)
    values = 0
    for c in clusters:
        m3, m4, m5 = fifth(c, p, q, g3, g4)
        values = c.extract(m4)-values
        for w, coeff in words(c, m5).items():
            data[w] += coeff * (-1 if c.j==2 else 1)
    bilinear = {w:x for w,x in data.items() if len(w)==2}
    higher = max(abs(x) for w,x in data.items() if len(w)>2)
    assert higher < 1e-5
    if verbose:
        print("p q g3 g4", *(f"{z:.10f}" for z in (p, q, g3, g4)))
        print("fourth", *(f"{z:.9f}" for z in values))
        for w, coeff in sorted(bilinear.items()):
            if abs(coeff) > 1e-6:
                print("fifth", w, f"{coeff:.8f}")
        print("largest absolute higher coefficient below", 1e-5)
        print("g5*", f"{-pi_mass(bilinear):.8f}")
    return data, bilinear, values


if __name__ == "__main__":
    solve(1/64)
