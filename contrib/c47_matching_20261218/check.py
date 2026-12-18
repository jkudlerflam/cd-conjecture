"""Finite tests for the C47 massive matching review. NumPy and standard library."""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "routeA_demonstrator"))
from cell import cell_ops, inter_cell, kron, X, Z  # noqa: E402


def constants():
    # e < sqrt(8) from e <= 1+1+1/2+(1/6)/(1-1/4).
    assert (Q(5, 2)+Q(1, 6)/(1-Q(1, 4)))**2 < 8
    gap = Q(2, 5)
    v = 6*2**2304
    aA = Q(16, 5)*2**1152
    s1, t2 = 2*v/gap, 24*v**2/gap
    s2 = 2*t2/gap
    C = 12*s2*v + 96*(2*s1*s2+s2**2)*aA + 384*s1**2*v + 16384*s1**3*(aA+v)
    assert C <= 2**25*v**5 < 2**11560
    t = Q(1, 2**12000)
    b, r = t*v+t*t*t2, C*t**3
    assert t <= gap/(64*v) and 2*b+r <= Q(3, 2) and b+r < Q(1, 5)
    assert 4*r/(Q(9, 32)*t*t) < Q(1, 2**435)
    for p in range(2, 257):
        assert comb(3*p-3, p-2) <= (p-1)*8**(p-1)
    for p in range(2, 8):
        # Enumerate Prüfer words and the incidence factorials.
        z = 0
        for w in product(range(p), repeat=p-2):
            y = 1
            for i in range(p):
                y *= factorial(1+w.count(i))
            z += y
        assert z == factorial(p-2)*comb(3*p-3, p-2)
    print('rational sufficient interval and tree counts passed')


def original():
    A, ports, code, q = cell_ops(kap=.6)
    C = kron(X, X, X, X, X)
    grading = np.diag(kron(Z, Z, Z, Z, Z))
    assert np.array_equal(grading, (-1.)**(.5-q))
    assert np.max(abs(A*q - q[:, None]*A)) < 1e-13
    assert np.max(abs(C@A@C-A)) < 1e-13
    assert np.max(abs(C@code-code@X)) < 1e-13
    assert np.max(abs(A@code)) < 1e-13
    # Assemble simultaneous charge eigenstates and both embedded images.
    used = set()
    for charge in np.unique(q[grading == 1]):
        block = np.where(q == charge)[0]
        e, v = np.linalg.eigh(A[np.ix_(block, block)])
        for i in np.where(e > 1e-8)[0]:
            s = len(used)//2
            psi = np.zeros(32)
            psi[block] = v[:, i]
            assert np.linalg.norm(A@C@psi-e[i]*(C@psi)) < 1e-12
            assert np.linalg.norm((q+charge)*(C@psi)) < 1e-12
            k = (charge-.5)/2
            assert int(k) == k
            assert e[i]/2 > .2-1e-13
            charges = [1, 2*k-1, -1, 1-2*k]
            for bit in [0, 1]:
                pair = (4*s+2*bit, 4*s+2*bit+1)
                assert .5-bit+sum(charges[2*bit:2*bit+2]) == charge*(-1)**bit
                assert pair not in used
                used.add(pair)
    assert len(used) == 30 and len({x for pair in used for x in pair}) == 60
    # Full two-cell solve via reshaping and the one-cell eigenbasis.
    a2, V, G, _ = inter_cell(Jp=2, Jz=-1, kap=.6)
    G2 = np.kron(G, G)
    B = V@G2
    e, W = np.linalg.eigh(A)
    assert np.sum(abs(e) < 1e-12) == 2 and abs(e[2]-.4) < 1e-12
    rhs = B.reshape(32, 32, 4).transpose(2, 0, 1)
    d = e[:, None]+e[None, :]
    sol = W@((W.T@rhs@W)/np.where(d < 1e-7, np.inf, d))@W.T
    sol = sol.transpose(1, 2, 0).reshape(1024, 4)
    assert np.linalg.norm(a2@sol-B) < 1e-12
    want = -20505/11648*np.eye(4)+243/11648*np.kron(Z, Z)
    want[1, 2] = want[2, 1] = -9/32
    err = np.max(abs(B.T@sol+want))
    assert err < 1e-12
    print(f'cell gap {e[2]:.9g}, 15 excited doublets, second-order error {err:.3g}')


def restricted():
    # Two auxiliary modes per site, valid occupations 00 and 11.
    # Three cells, with genuine noncommuting logical and auxiliary interactions.
    eye = np.eye(8)
    valid = np.diag([1., 0., 0., 1.])
    flip = np.zeros((4, 4))
    flip[0, 3] = flip[3, 0] = 1.
    h = np.kron(np.eye(2), np.diag([0., .37, .51, .88]))
    l = np.kron(X, valid+.4*flip)
    r = np.kron(X, .5*valid-flip)
    u = np.kron(Z, valid+.3*flip)
    def site(a, i):
        return kron(*[a if i == j else eye for j in range(3)])
    mass = sum(site(h, i) for i in range(3))
    edges = []
    for i in range(3):
        j = (i+1) % 3
        edges.append(.07*site(l, i)@site(r, j)-.09*site(u, i)@site(u, j))
    valid_ids = np.diag(kron(*[np.kron(np.eye(2), valid)]*3)) == 1
    par = np.diag(kron(*[np.kron(Z, np.eye(4))]*3))
    def spec(H, mask):
        return np.linalg.eigvalsh(H[np.ix_(mask, mask)])
    worst = 0.
    for sign in [1, -1]:
        vp = spec(mass+sum(edges), valid_ids & (par == sign))
        grids = []
        for I in range(8):
            keep = [edges[i] for i in range(3) if not (I & (1 << i | 1 << ((i+1) % 3)))]
            grids.append(spec(mass+sum(keep), par == sign))
        for beta in [.5, 2., 11., 40.]:
            z = (1+np.exp(-beta*.37))*(1+np.exp(-beta*.51))
            rr = (np.exp(-beta*.37)+np.exp(-beta*.51))/z
            target = np.exp(-beta*vp).sum()
            got = sum((-rr)**I.bit_count()*np.exp(-beta*v).sum() for I, v in enumerate(grids))
            worst = max(worst, abs(got/target-1))
    assert worst < 1e-11
    print(f'parity-resolved inclusion-exclusion error {worst:.3g}')


if __name__ == '__main__':
    constants()
    original()
    restricted()
