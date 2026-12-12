"""Spin-basis diagonalization for Cd63b. Run with python3 check_ed.py."""

import os

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS",
                 "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
import sys
sys.dont_write_bytecode = True

from functools import lru_cache
from itertools import combinations
from math import cos, hypot, pi, sin, sqrt

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh


@lru_cache(maxsize=10)
def basis_operators(N, m):
    """Each 1 is a down spin. Move it one site forward on an oriented bond."""
    words = np.array(sorted(sum(1 << i for i in subset)
                            for subset in combinations(range(N), m)),
                     dtype=np.int64)
    src, dst = [], []
    for j in range(N):
        a, b = 1 << j, 1 << ((j + 1) % N)
        cols = np.flatnonzero(((words & a) != 0) & ((words & b) == 0))
        src.append(cols)
        dst.append(np.searchsorted(words, words[cols] ^ (a | b)))
    src, dst = np.concatenate(src), np.concatenate(dst)
    size = len(words)
    move = coo_matrix((np.ones(len(src)), (dst, src)),
                      shape=(size, size)).tocsr()
    # Each forward flippable bond has one oppositely oriented partner.
    zz = N / 4 - np.bincount(src, minlength=size)
    return move, zz


def spin_energy(N, m, jp, dm, jz):
    """Lowest energy with the field removed. Keep both terms at N=2."""
    if m == 0 or m == N:
        return N * jz / 4, 0., 1
    move, zz = basis_operators(N, m)
    hop = 0.5 * (jp + 1j * dm) if dm else 0.5 * jp
    H = hop * move + np.conj(hop) * move.T + diags(jz * zz, format="csr")
    size = len(zz)
    if size <= 128:
        vals, vecs = np.linalg.eigh(H.toarray())
    else:
        v0 = np.random.default_rng(1000 * N + m).standard_normal(size)
        vals, vecs = eigsh(H, k=1, which="SA", tol=2.e-12,
                           v0=v0, maxiter=3000, ncv=30)
    energy = vals[0].real
    vec = vecs[:, 0]
    err = np.linalg.norm(H @ vec - energy * vec) / hypot(jp, dm)
    assert err < 2.e-9, (N, m, err)
    return float(energy), float(err), size


def ground(N, bond):
    jp, dm, jz, B = bond
    J = hypot(jp, dm)
    field = abs(B)
    best = N * (jz / 4 - field / 2)
    largest, errmax, sector, tried = 1, 0., 0, 0
    # The m and N-m kinetic spectra agree by spin reversal and conjugation.
    for m in range(1, N // 2 + 1):
        # For N <= 18 diagonalize every inequivalent sector. Beyond 18 use
        # the analytic lower bound from PROOF.md before allocating a matrix.
        lower = N * (jz / 4 - field / 2) + m * field
        lower -= (J + jz) * sin(pi * m / N) / sin(pi / N)
        if N > 18 and lower > best + 1.e-9 * J:
            continue
        val, err, size = spin_energy(N, m, jp, dm, jz)
        val += field * (m - N / 2)
        assert val >= lower - 2.e-9 * J, (N, m, val, lower)
        tried += 1
        if val < best:
            best, sector = val, m
        largest = max(largest, size)
        errmax = max(errmax, err)
    return best, sector, largest, errmax, tried


def scale(bond):
    jp, dm, jz, B = bond
    J = hypot(jp, dm)
    spectrum = [jz / 4 + B / 2, jz / 4 - B / 2,
                -jz / 4 + J / 2, -jz / 4 - J / 2]
    M = (max(spectrum) - min(spectrum)) / 2
    assert M >= (0.5 - 1.e-14) * J
    return M


def bonds(L, rng):
    # The first two cases at each size test the endpoints of the strip.
    # Sample both field signs and both hopping orientations.
    fields = ([0., 0., 0., 0., .1, .25, .5, .75, 1., 1.5]
              if L <= 9 else [.91, .925, .92, .94, .96, .93, .95, 1.2])
    for i, f in enumerate(fields):
        c = (1 / sqrt(2) if i == 0 else
             0. if i == 1 else rng.uniform(0., 1 / sqrt(2)))
        J = rng.uniform(.45, 1.85)
        alpha = rng.uniform(-pi, pi)
        if L <= 9 and i in (0, 1):
            alpha = 0.
        if i >= 2:
            f += rng.uniform(-.07, .07) if L <= 9 else rng.uniform(-.008, .008)
        B = rng.choice([-1, 1]) * J * (1 - c) * f
        yield -J * cos(alpha), -J * sin(alpha), -J * c, float(B)
    # Extra cases near a compatible phase. An arbitrary phase can depress
    # Q substantially through the energy cost on the shorter ring.
    near = np.random.default_rng(7300 + L)
    for _ in range(2):
        J = near.uniform(.45, 1.85)
        c = near.uniform(.01, .3)
        alpha = (2*pi*near.integers(0, L) + near.uniform(-.25, .25))/L
        f = near.uniform(.954, .966) if L >= 10 else near.uniform(.05, .65)
        B = near.choice([-1, 1])*J*(1-c)*f
        yield -J * cos(alpha), -J * sin(alpha), -J * c, float(B)


def main():
    rng = np.random.default_rng(6302)
    worst, arg, errmax, largest, pairs, tries, nrandom = -np.inf, None, 0., 0, 0, 0, 0
    interior, random_arg = -np.inf, None
    for L in range(2, 13):
        qmax = -np.inf
        sectors = set()
        for i, bond in enumerate(bonds(L, rng)):
            jp, dm, jz, B = bond
            J = hypot(jp, dm)
            c = -jz / J
            s = sqrt(1 - c*c)
            cap = (2.8 if c <= 1/3 else 3.) * pi * s + 2*L*np.tan(pi/(4*L))
            assert cap <= 2*sqrt(2)*pi + 4*(sqrt(2)-1) + 1.e-12
            e1, m1, d1, r1, k1 = ground(L, bond)
            e2, m2, d2, r2, k2 = ground(2 * L, bond)
            Q = L * (e2 - 2 * e1) / scale(bond)
            assert Q <= cap + 1.e-8, (L, bond, Q, cap)
            pairs += 1
            nrandom += int(i >= 2)
            tries += k1 + k2
            errmax = max(errmax, r1, r2)
            largest = max(largest, d1, d2)
            sectors.add(m2)
            qmax = max(qmax, Q)
            if Q > worst:
                worst, arg = Q, (L, i, bond, m1, m2)
            if i >= 2 and Q > interior:
                interior, random_arg = Q, (L, i, bond, m1, m2)
        print(f"L={L:2d}  largest Q={qmax:.10f}  2L minority counts={sorted(sectors)}")
    print(f"{pairs} pairs ({nrandom} interior bonds), {tries} nontrivial matrices")
    print(f"largest dimension={largest}, max residual / J={errmax:.3g}")
    print(f"max Q={worst:.12f} at (L, sample, bond, m1, m2)={arg}")
    print(f"max interior Q={interior:.12f} at {random_arg}")
    print(f"uniform bound={2*sqrt(2)*pi+4*(sqrt(2)-1):.12f}")


if __name__ == "__main__":
    main()
