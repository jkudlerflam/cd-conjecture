"""Represent every reciprocal three-channel prediction by the two speed endpoints."""
import numpy as np
from folded import model
from reciprocal import exact, mid


def block(M):
    return np.stack((M[:4, :4], M[4:, 4:], M[:4, 4:], M[4:, :4]))


def design(rays, speed):
    D, E, P = rays
    return np.block([[D, np.zeros_like(D)],
                     [speed*E, np.zeros_like(E)],
                     [np.zeros_like(P), speed**2*P]])


def assemble(rays, speed, M):
    return (design(rays, speed)@block(M).reshape(4, 16)).reshape(-1, 4, 4)


def distribute(f, v, a, b):
    assert 0 <= a < b and np.all((v >= a) & (v <= b))
    out = np.zeros((2, 8, 8))
    for F, s in zip(f, v, strict=True):
        y = np.r_[F[:, 0]+F[:, 1], F[:, 0]-F[:, 1]]
        M = np.outer(y, y)
        t = s*s/((a+b)*s-a*b) if s else 0.
        M[:4, 4:] *= t
        M[4:, :4] *= t
        out[0] += M*((b-s)/(b-a))
        out[1] += M*((s-a)/(b-a))
    return out


def recover(X):
    e, V = np.linalg.eigh(X)
    assert min(e) > -1.e-11
    u, w = np.split((np.sqrt(np.maximum(e, 0))[:, None]*V.T), 2, axis=1)
    return np.stack(((u+w)/2, (u-w)/2), axis=2)


def test():
    rng = np.random.default_rng(20261219)
    worst = 0.
    count = 0
    for L in (128, 256):
        for average in (True, False):
            rays = tuple(map(mid, exact(L, average)))
            for a, b in ((0., 1.), (.01, .29), (.29, .2900001)):
                for n in (1, 3, 19, 37):
                    v = rng.uniform(a, b, n)
                    if n > 1 and a > 0:
                        v[:2] = [a, b]
                    F = rng.normal(size=(n, 4, 2))

                    def predict(v, F):
                        logs = np.column_stack([np.log(v), np.zeros_like(v)])
                        return np.concatenate(model(L, F, logs, average))

                    raw = predict(v, F)
                    A, B = distribute(F, v, a, b)
                    midpoint = assemble(rays, a, A)+assemble(rays, b, B)
                    if a:
                        alt = predict(np.repeat([a, b], 8),
                                      np.concatenate((recover(A), recover(B))))
                    else:
                        # The zero-speed endpoint is understood by continuity.
                        alt = assemble(rays, 0., A) + predict(np.repeat(b, 8), recover(B))
                    for z in (midpoint, alt):
                        err = np.linalg.norm(raw-z)/np.linalg.norm(raw)
                        worst = max(worst, err)
                    count += 1
    assert worst < 1.e-11
    print("tested", count, "families, largest relative difference", f"{worst:.5g}")


if __name__ == "__main__":
    test()
