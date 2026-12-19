"""Uniform real-space speed diagnostics, in physical site and time units."""
import numpy as np


def window(r, w):
    """Six convolutions of the normalized w-site box with center r."""
    z = np.ones(1)
    for _ in range(6):
        z = np.convolve(z, np.ones(w)/w)
    x = r+np.arange(-3*(w-1), 3*(w-1)+1)
    return x, z


def sample(c, anchors, r, w):
    """Average separated measurements. Last columns use order-six differences."""
    x, z = window(r, w)
    assert min(x) >= 8 and max(x)+max(anchors)+3 <= c.shape[1]-3
    weights = [np.dot(z, x.astype(float)**-k) for k in (2, 3, 4)]
    d1 = np.array([-1, 9, -45, 0, 45, -9, 1])/60
    d2 = np.array([2, -27, 270, -490, 270, -27, 2])/180
    cs = np.array([np.mean([c[k, x+i+j, :8, :8] for k, i in enumerate(anchors)],
                           axis=0) for j in range(-3, 4)])  # shift, r, left, right
    cs = np.einsum('r,srab->sab', z, cs)
    return (weights, cs[3], np.einsum('s,sab->ab', d1, cs),
            np.einsum('s,sab->ab', d2, cs))


def moments(data):
    (w2, w3, w4), a, d, dd = data
    u = -(a[:4, :4]+a[:4, :4].T)/(2*w2)
    b = (a[4:, :4]-a[:4, 4:])/(4*w3)
    q = a[4:, 4:]/(6*w4)
    return u, (b+b.T)/2, (q+q.T)/2


def norm(x):
    return np.linalg.norm(x)


def diagnostics(data):
    (w2, w3, w4), a, d, dd = data
    u, b, q = moments(data)
    h, v = np.linalg.eigh(u)
    od, do, ddt = a[:4, 4:], a[4:, :4], a[4:, 4:]
    out = dict(station=norm(od+do)/(norm(od)+norm(do)), eig=h)
    if min(h) > 0:
        s = v / np.sqrt(h)
        B, Q = s.T @ b @ s, s.T @ q @ s
        out.update(B=np.linalg.eigvalsh(B), Q=np.linalg.eigvalsh(Q),
                   residual=np.linalg.eigvalsh(Q-B@B))
    # Use the first right derivative on each side independently.
    A = d[:4, :4]
    T = np.linalg.solve(A, -od)
    S = np.linalg.solve(dd[:4, :4], -ddt)
    out.update(T=np.linalg.eigvals(T), S=np.linalg.eigvals(S),
               closure=norm(ddt+d[4:, :4] @ T)/norm(ddt),
               defect=norm(ddt+dd[:4, :4] @ T @ T)/norm(ddt),
               condition=np.linalg.cond(A))
    return out
