"""Independent synthetic strip and infinite-line calculation for both filters."""
import numpy as np
from smoothfit import sample, stress_fit
from speeds import window, diagnostics


def synthetic(L, x, w):
    mat = np.zeros((L, 10, 10))
    i, z = window(x, w)
    v = np.array([.07, -.07, .31, -.31])
    u, h = v[[0, 2]], np.array([.2, .03])
    k = np.pi/L
    for j in range(i[-1]+5, L-2):
        d = j-i.astype(float)
        a, b, q = [np.dot(z, d**-p) for p in (2, 3, 4)]
        mat[j, :4, :4] = -a*np.eye(4)
        mat[j, :4, 4:8] = -np.diag(2*v*b)
        mat[j, 4:8, :4] = np.diag(2*v*b)
        mat[j, 4:8, 4:8] = np.diag(6*v*v*q)
        # Sum over the four sign choices on the doubled strip.
        for eta in (-1, 1):
            for rho in (-1, 1):
                r = eta*(i+.5)-rho*(j+.5)
                kern = k*k/(2-2*np.cos(k*r))
                C = .5*kern[:, None]**2-2*h[None, :]*k*k*kern[:, None]
                mat[j, 8, 8] += z@C@u**2/(4*np.pi**2)
                mat[j, 9, 9] += eta*rho*(z@C@u**4)/(4*np.pi**2)
    return mat, v, u, h


def test(L):
    shapes, vals, drifts = [], [], []
    for x in (L//4, 3*L//8):
        for w in ([4, 5, 7] if L == 128 else [5, 7, 11]):
            mat, v, u, h = synthetic(L, x, w)
            for r in range(6*(w-1)+8, int(.44*L)+1, 4):
                data, K, m = sample(mat, x, w, r)
                t = diagnostics(data)
                for name, target in [('B', v), ('Q', v*v)]:
                    np.testing.assert_allclose(np.sort(t[name]), np.sort(target), atol=2e-13)
                for name, target in [('T', v), ('S', v*v)]:
                    drifts.append(max(abs(np.sort(t[name])/np.sort(target)-1)))
                shapes.append(K)
                vals.append(m)
    target = [sum(u**2), h@u**2, 0., sum(u**4), h@u**4, 0.]
    res = stress_fit(shapes, vals)
    err = max(abs(np.array(res)-target))
    assert err < 2e-12 and max(drifts) < 1e-4
    print(L, "stress fit error", f"{err:.3g}", "worst stencil drift", f"{max(drifts):.3g}")


if __name__ == '__main__':
    for size in [128, 256]:
        test(size)
