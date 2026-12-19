"""Independent finite matrix checks of the exterior derivative and spin signs."""
from pathlib import Path
import sys

import numpy as np
from flint import ctx

from beta import probabilities
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"d4_domain_reader_20261219"))
from junction import I, X, Y, Z, V, both, place, cost, bad, p as heads


def high():
    rot = np.diag(np.exp(1j*np.pi*np.array([-1, 1])/8))
    U, W = both(rot, I), both(I, rot)
    A, B = U@bad@U.conj().T, W@cost@W.conj().T/2
    D = place(1, B)+place(2, A)+place(3, B)
    # Differentiate the entire six-site inverse in the direction -d/dkappa.
    dD = 4*(place(1, B)+place(3, B))
    p = np.array([[1-1j], [1+1j]])/2
    column = U@V@p
    head = U@heads
    err = []
    for l, r in [(0, 0), (1, 0), (0, 1), (1, 1)]:
        inject = both(head if l else np.eye(4), column, head if r else np.eye(4))
        sol = np.linalg.solve(D+l*place(0, A)+r*place(4, A), inject)
        derivative = -sol.conj().T@dD@sol  # negative return
        if not l and not r:
            expect = (-40*np.eye(16)+4*np.sqrt(2)*both(I, X, Y, I))/49
            err.append(np.linalg.norm(derivative-expect))
        else:
            # Project onto the indicated terminal-turn algebra.
            ops = [both(L, R) for L in ([I, X] if l else [np.eye(4)])
                   for R in ([I, Y] if r else [np.eye(4)])]
            pred = sum(O*np.vdot(O, derivative).real/len(O) for O in ops)
            err.append(np.linalg.norm(derivative-pred))
    assert max(err) < 1e-12, err
    print("negative high derivative error < 1e-12")


def ends(n):
    h = 34, 32, -24, 48
    mass, field = -13, 1
    p = probabilities(n, h, mass, field)
    q = 2**n
    P, d = both(*([Z]*n)), np.eye(q)
    H = np.zeros(((n+1)*2*q,)*2)
    slots = [slice(j*2*q, (j+1)*2*q) for j in range(n+1)]
    u, v, w, r = h
    for j, J in enumerate(slots):
        H[J, J] = both(mass*Z+field*(2*j-n)*I, d)
        if j:
            a = both(*([Z]*(j-1)+[X]+[I]*(n-j)))
            H[J, slots[j-1]] = np.block([[u*d, v*a], [w*a, r*d]])
            H[slots[j-1], J] = H[J, slots[j-1]].T
    eig, T = np.linalg.eigh(H)
    assert eig[q]-eig[0] > 1e-6
    W = T[:, :q]@T[:q, :q].T
    W /= np.linalg.norm(W[:, 0])
    assert np.linalg.norm(W.T@W-d) < 1.e-10
    L = np.zeros((q, q), complex)
    R = np.zeros_like(L)
    for j, J in enumerate(slots):
        assert np.linalg.norm(W[J].T@W[J]-float(p[j])*d) < 1e-10
        if j < n:
            L += W[J].T@both(*([I]*n+[X]))@W[J]
        if j:
            R += W[J].T@both(-Z, Y, *([I]*(n-1)))@W[J]
    b1 = both(Y, *([I]*(n-1)))
    bn = both(*([Z]*(n-1)+[Y]))
    assert np.linalg.norm(L-1j*float(1-p[n])*P@bn) < 1e-10
    assert np.linalg.norm(R+float(1-p[0])*b1) < 1e-10
    print("n", n, "end sign errors < 1e-10")


if __name__ == "__main__":
    ctx.prec = 640
    high()
    for length in (2, 4, 6):
        ends(length)
