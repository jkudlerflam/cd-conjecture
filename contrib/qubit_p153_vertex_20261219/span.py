"""Certify the full reflection-allowed flux span at finite strip geometries."""
import numpy as np
from flint import arb, arb_mat, ctx
from cheb import ball_pair
from reciprocal import mid
from tilt import kernels


def certify(L):
    x = np.arange(27).reshape(3, 3, 3)
    other = x[::-1].transpose(0, 2, 1)
    keep = np.flatnonzero(x <= other)
    odd = np.flatnonzero(x < other)
    assert len(keep) == 15 and len(odd) == 12
    S, A = [], []
    for k in range(1, 16):
        t = arb(k)/16
        F = ball_pair(L, t, True, True)[9:]
        np.testing.assert_allclose(mid(F), kernels(L, float(t), True)[2],
                                   rtol=3.e-12, atol=1.e-11)
        f = F[other.ravel()][:, [0, 1, 3, 2]]
        assert all(z.contains(0) for z in (F-f).ravel())
        S.extend([F[keep, 0], F[keep, 1], F[keep, 2]+F[keep, 3]])
        A.append(F[odd, 2]-F[odd, 3])
    for name, rows in (("symmetric", S), ("skew", A)):
        M = arb_mat(np.array(rows, dtype=object).tolist())
        det = (M.transpose()*M).det()
        assert det > 0
        print(L, name, M.nrows(), M.ncols(), "Gram det", det.str(10))


if __name__ == "__main__":
    ctx.prec = 320
    for L in (128, 256):
        certify(L)
