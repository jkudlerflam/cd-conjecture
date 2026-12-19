"""Bound simultaneous folded direct and image fits to all 27 covariance rows."""
import sys
import numpy as np
from flint import arb, arb_mat
from all_speeds import check, bracket
from cheb import ball_pair, conversion, N, roots
from reciprocal import as_ball, sq, mid
from folded import pair
from arms import data, factors


def curve(L):
    result = []
    for part in range(3):
        values = []
        for j, x in enumerate(roots()):
            z = (part+x+arb(1)/2)/3
            D = ball_pair(L, 1-z*z, True, arms=True)
            values.append(D.ravel().tolist())
            if j in (8, 41):
                V = [2-float(z)**2, float(z)**2]
                A = pair(L, np.log(V[0]/V[1]))[0]
                B = factors(L, V).reshape(18, 2, 2)
                cmp = np.concatenate([A, B]).reshape(27, 4)[:, [0, 3, 1, 2]]
                np.testing.assert_allclose(mid(D), cmp, rtol=1.e-10, atol=1.e-10)
        table = conversion()*arb_mat(values)
        E = np.array(table.tolist(), dtype=object).reshape(N, 27, 4)
        E += arb(0, '1e-13')
        assert max(float(a.rad()) for a in E.flat) < 1.01e-13
        result.append(E)
    return np.concatenate(result)


def report(L, parts=8):
    arms, rows = data(L)
    X = curve(L)
    single = ball_pair(L, arb(0), True, arms=True)
    for metric in ("raw", "unit"):
        y = as_ball(np.concatenate([rows[0], arms.reshape(18, 4, 4)]))
        if metric == "unit":
            diag = np.arange(4)
            m = (y[:9, diag, diag]**2).mean(axis=0)
            w = np.array([1/a.sqrt().sqrt() for a in m])
            y *= w[:, None]*w
        for key in ("arms", "both"):
            Y = y.copy()
            D, S = X.copy(), single.copy()
            if key == "arms":
                D, S, Y = D[:, 9:], S[9:], Y[9:]
                Y = Y/sq(Y).sqrt()
            else:
                ratio = (sq(y[:9])/sq(y[9:])).sqrt()
                Y[9:] *= ratio
                D[:, 9:] *= ratio
                S[9:] *= ratio
                Y = Y/sq(Y).sqrt()
            for model, q, refinement in (
                ("reciprocal", np.broadcast_to(S, D.shape).copy(), 1),
                ("free", D, parts)
            ):
                a, b = check(Y, q, 3, refinement)
                assert 0 < a < b
                print(L, metric, key, model, bracket(a, b), flush=True)


if __name__ == '__main__':
    report(int(sys.argv[1]), int(sys.argv[2]))
