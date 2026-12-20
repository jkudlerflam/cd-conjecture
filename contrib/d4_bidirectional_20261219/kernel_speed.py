"""Recover the full cofactor norm from a two-column kernel."""
from flint import acb, acb_mat, arb
from reflection import pf


def cofactor_norm(M):
    """At a simple Pfaffian root, enclose the norm over unordered deletions."""
    A = M.tolist()
    pivots = []
    scale = arb(1)
    while len(A) > 2:
        j = max(range(1, len(A)), key=lambda i: float(abs(A[0][i])))
        p = A[0][j]
        assert abs(p) > 0
        scale *= abs(p)
        ids = [k for k in range(1, len(A)) if k != j]
        a = [A[0][k] for k in ids]
        b = [A[j][k] for k in ids]
        pivots.append((j, p, a, b))
        A = [[A[r][s] - (a[t]*b[u] - a[u]*b[t])/p
              for u, s in enumerate(ids)] for t, r in enumerate(ids)]
    assert 0 in A[0][1]
    x = [acb(1), acb(0)]
    y = [acb(0), acb(1)]
    for j, p, a, b in reversed(pivots):
        for v in (x, y):
            left = sum(t*u for t, u in zip(b, v))/p
            right = -sum(t*u for t, u in zip(a, v))/p
            v.insert(0, left)
            v.insert(j, right)
    area = sum(abs(x[i]*y[j] - x[j]*y[i])**2
               for i in range(len(x)) for j in range(i))
    assert area > 0
    return scale * area.sqrt()


def speed(K, L, z, cs):
    r = K.nrows()//2
    dp = r*z**(r-1)
    for j, b in enumerate(cs, 1):
        dp += j*z**(j-1)*b
        if 2*j != r:
            dp += (r-j)*z**(r-j-1)*b
    norm = cofactor_norm(acb_mat(K) + acb_mat(L)*z)
    return 64*abs(dp*pf(K))/(121*norm)
