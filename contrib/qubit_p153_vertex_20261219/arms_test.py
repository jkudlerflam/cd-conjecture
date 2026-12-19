"""Compare both directions against explicit state vectors and Pauli actions."""
import numpy as np
from arms_measure import scan
from dense_test import dense, local, Z


def test(p):
    L = 12
    m = Z.MPS.random(L, p, 20, np.random.default_rng(17001217+p))
    m.schmidt_form()
    state = dense(m)
    w = np.zeros((2, L))
    w[:, 1:3] = [[.23, .77], [-.4, .91]]
    sites, vals, err = scan(m, w, False)
    def outer(weight, side):
        nonlocal err
        y = np.concatenate([sum(row[j]*local(state, j) for j in np.flatnonzero(row))
                            for row in weight])
        means = y@state.conj()
        err = max(err, np.max(abs(vals[side]-means)))
        centered = y-means[:, None]*state
        for j, a in zip(sites, vals["arm_"+side], strict=True):
            err = max(err, np.max(abs(centered.conj()@local(state, j).T-a)))
        return centered
    x, z = outer(w, "left"), outer(w[:, ::-1], "right")
    err = max(err, np.max(abs(vals["corr"]-x.conj()@z.T)))
    assert err < 1.e-12
    print(L, p, "sites", sites, "error", f"{err:.5g}")


if __name__ == '__main__':
    for parity in (0, 1):
        test(parity)
