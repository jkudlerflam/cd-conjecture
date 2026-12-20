"""Certify simultaneous flux interpolation at both filter geometries."""
import numpy as np
from flint import arb, arb_mat, ctx
from cheb import ball_pair


def certify():
    h = np.arange(27).reshape(3, 3, 3)
    reflected = h[::-1].transpose(0, 2, 1)
    keep = np.flatnonzero(h <= reflected)
    skew = np.flatnonzero(h < reflected)
    assert len(keep) == 15 and len(skew) == 12
    S, A = [], []
    for k in range(1, 32):
        t = arb(k)/32
        F = np.array([ball_pair(L, t, True, True)[9:] for L in (128, 256)])
        g = F[:, reflected.ravel()][:, :, [0, 1, 3, 2]]
        assert all(z.contains(0) for z in (F-g).ravel())
        S.extend([F[:, keep, 0].ravel(), F[:, keep, 1].ravel(),
                  (F[:, keep, 2]+F[:, keep, 3]).ravel()])
        A.append((F[:, skew, 2]-F[:, skew, 3]).ravel())
    for name, rows in (("symmetric", S), ("skew", A)):
        M = arb_mat(np.asarray(rows).tolist())
        det = (M.transpose()*M).det()
        print(name, M.nrows(), M.ncols(), "Gram det", det.str(10))
        assert det > 0


if __name__ == "__main__":
    ctx.prec = 960
    certify()
