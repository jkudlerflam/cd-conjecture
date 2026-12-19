"""Cross-check incoming left mixtures against every underlying unfiltered row."""
import numpy as np

from scan import Z, scan
from smoothed import smoothed, filters


def test(P):
    m = Z.MPS.random(28, P, 21, np.random.default_rng(421+P))
    m.schmidt_form()
    anchors = list(range(2, 20))
    W = np.zeros((4, m.L))
    W[0, 2:7] = .2
    W[1, [3, 7, 8]] = [.2, -.25, .37]
    W[2, 7:18] = np.arange(1, 12)/66
    W[3, 19] = 1
    old, rows, err = scan(m, anchors, False)
    means, left, corr, e = smoothed(m, W, False)
    err = max(e, err, np.max(abs(left-W@old)), np.max(abs(means[11:]-old[11:])))
    for k, w in enumerate(W):
        j = np.flatnonzero(w)[-1]+5
        assert not np.any(corr[k, :j])
        target = np.einsum('a,ajbc->jbc', w[anchors], rows[:, j:])
        err = max(err, np.max(abs(corr[k, j:]-target)))
    assert err < 2e-12
    print(f"parity {P} maximum absolute error {err:.4g}")


if __name__ == '__main__':
    for L in (128, 256):
        grid, W = filters(L)
        np.testing.assert_allclose(W.sum(axis=1), 1.)
        np.testing.assert_allclose(W@np.arange(L), grid[:, 0])
    test(0)
    test(1)
