"""Check the full pair matrix including all complex phases against dense states."""
from itertools import product

import numpy as np
from measure import Z, OPS, matrix


def dense(m):
    psi = []
    for word in product(range(2), repeat=m.L):
        x, p = np.ones(1), 0
        for i, b in enumerate(word):
            block = m.A[i].get((p, b))
            if block is None:
                x = np.zeros(1)
                break
            x = x @ block
            p ^= b
        psi.append(x[0])
    return np.array(psi)


def apply(psi, L, i, ops, adjoint=False):
    z = psi.reshape([2] * L)
    for k, op in ops.items():
        y = op.conj().T if adjoint else op
        z = np.moveaxis(np.tensordot(y, z, axes=(1, i+k)), 0, i+k)
    return z.ravel()


def test(P):
    m = Z.MPS.random(12, P, 15, np.random.default_rng(167+P))
    m.schmidt_form()
    psi = dense(m)
    anchors = [0, 1, 2, 3, 4]
    means, c = matrix(m, anchors, False)
    err = 0.
    for j in range(m.L-3):
        for b, probe in enumerate(OPS):
            ket = apply(psi, m.L, j, probe)
            r = np.vdot(psi, ket)
            err = max(err, abs(means[j, b]-r))
            for k, i in enumerate(anchors):
                if j < i+4:
                    continue
                for a, ops in enumerate(OPS):
                    for h in (0, 1):
                        left = apply(psi, m.L, i, ops, bool(h))
                        raw = np.vdot(left, ket) - np.vdot(left, psi)*r
                        err = max(err, abs(raw - c[k, j, a, b, h]))
    assert err < 1e-12
    print(f"parity {P} max error {err:.3g}")


if __name__ == "__main__":
    test(0)
    test(1)
