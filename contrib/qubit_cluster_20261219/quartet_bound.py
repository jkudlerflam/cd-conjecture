"""Certified relaxation and Dirichlet bounds on the infinite quartet energy."""
from itertools import product
from math import comb
import sys

from flint import arb, ctx
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
import sympy

from atom_bound import critical
from quartet import u as us, lam, seed, entry
from vacuum_sum import pieces

ctx.prec = 192


def constant_bound(u):
    """Short tagged intervals, leading pivots of M-10^-6 I."""
    for m in range(2, 16):
        n = m-1
        D = sympy.Matrix(n, n, lambda i, j: 2*(i == j)-int(abs(i-j) == 1))
        # Use a rational lower endpoint of the hopping, valid for every u.
        v = sympy.Rational(4447433274, 10**9)
        assert u > arb(int(v.p))/int(v.q)
        M = D**2+(v-4)*D-sympy.eye(n)/10**6
        if n > 1:
            M[1, 1] -= sympy.Rational(1, 3)
            M[-2, -2] -= sympy.Rational(1, 3)
        for k in range(1, n+1):
            assert M[:k, :k].det(method='domain-ge') > 0


def value(f, root):
    def poly(p):
        y = arb(0)
        for q in sympy.Poly(p, lam).all_coeffs():
            y = y*root+arb(int(q.p))/int(q.q)
        return y
    a, b = sympy.cancel(f).as_numer_denom()
    return poly(a)/poly(b)


def evaluate(u, scalar, formulas, size):
    v = 2-2*u
    l = (v+(v*v-4).sqrt())/2
    t = arb(3)/20
    assert abs(l) <= t
    alpha = (arb(4)/3)/(-2*v-arb(2)/3+2*l)
    seeds = {d: alpha**2*value(f, l) for d, f in formulas.items()}
    c = value(scalar, l)
    assert all(abs(y*y) <= 10**6*t**sum(d) for d, y in seeds.items())
    # S >= size+1, number of triples at most S^2.
    start = size+1
    ratio = t*(arb(start+1)/start)**5
    assert ratio < 1
    tail = 10**14*start**5*t**start/(1-ratio)
    r = ((u-2)-((u-2)**2-4).sqrt())/2
    assert r > 0 and r < 1
    xyz = [(i, j, k) for i in range(2, size-3) for j in range(2, size-i-1)
           for k in range(2, size-i-j+1)]
    assert len(xyz) == comb(size-3, 3)
    ix = {v: h for h, v in enumerate(xyz)}

    def source(i, j, k):
        a, b, d = map(seed, (i, j, k))
        return seeds[a, b, d]*l**((i-a+k-d)//2+j-b)

    f = [source(*d) for d in xyz]
    pot = {2: -2, 3: -arb(2)/3}
    unit = arb(1)
    rows, cols, data = [], [], []

    def add(a, b, weight):
        rows.append(ix[a])
        cols.append(ix[b])
        data.append(weight)

    moves = ((1, 0, 0), (1, -1, 0), (0, 1, -1), (0, 0, 1))
    for i, j, k in xyz:
        w = i, j, k
        add(w, w, -4*v+sum(pot.get(h, 0) for h in w))
        for p, q, z in moves:
            for h in (-2, -1, 1, 2):
                d = i+p*h, j+q*h, k+z*h
                if d in ix:
                    add(w, d, -u if abs(h) == 1 else unit)

    def trial():
        matrix = sp.csr_matrix((np.array(list(map(float, data))), (rows, cols)),
                               shape=(len(xyz),)*2)
        assert not (matrix-matrix.T).nnz
        x = spsolve(matrix, list(map(float, f)))
        x = list(map(lambda w: arb(float(w)), x))
        residual = f[:]
        for i, j, a in zip(rows, cols, data):
            residual[i] -= a*x[j]
        y = sum((p+q)*z for p, q, z in zip(f, residual, x))
        mass = [arb(0)]*(size+1)
        for d, q in zip(xyz, residual):
            mass[sum(d)] += abs(q)
        err = 10**8*sum(i*q*q for i, q in enumerate(mass))
        return y, err

    lower, _ = trial()
    for w in xyz:
        if sum(w) != size:
            continue
        for h in (0, 2):
            if w[h] == 2:
                add(w, w, -(2*u-3))
            else:
                p = list(w)
                p[h] -= 1
                p = tuple(p)
                # Subtract (u-3)f_n^2 + (2 f_n-f_{n-1})^2,
                # add (1-r)(f_n-f_{n-1})^2.
                add(w, w, -u-r)
                add(w, p, 1+r)
                add(p, w, 1+r)
                add(p, p, -r)
    upper, err = trial()
    band = lower.union(upper+err+tail)
    assert upper > lower
    print("u", u.str(18), "size", size, "points", len(xyz))
    print("Dirichlet", lower.str(17), "relaxed trial", upper.str(17))
    print("residual allowance", err.str(6), "tail", tail.str(6))
    print("chi", band.str(16, more=True))
    print("chi-c", (band-c).str(16, more=True))
    if size == 46:
        if u < arb(9)/2:
            assert abs(band-arb("0.0003488484254")) < arb("1.5e-11")
            assert abs(band-c-arb("80.1681695807304")) < arb("1.5e-11")
        else:
            assert abs(band-arb("0.00032513668207")) < arb("3.5e-13")
            assert abs(band-c-arb("82.9621165405560")) < arb("3.5e-13")


if __name__ == "__main__":
    size = int(sys.argv[1]) if len(sys.argv) > 1 else 46
    assert size >= 8
    constant_bound(critical())
    scalar = sympy.factor(sum(pieces()))
    formulas = {d: entry(*d).subs(us, 1-(lam+1/lam)/2)
                for d in product(range(2, 6), repeat=3)}
    for u in (critical(), arb(9)/2):
        evaluate(u, scalar, formulas, size)
