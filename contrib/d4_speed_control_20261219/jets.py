"""Test the angle derivatives through order n at a single finite-field place."""
from independent import R, P, M, WITNESS, calc, load, planar, denominator


def jet(n, read=load, places=WITNESS, denom=denominator):
    _, (p, root), *_ = places[n]
    E = R(root, p)
    B, C = calc(n, read(n, p), p, E)
    t = 1/R(denom(n), p)
    assert t == 1 and p > n
    values = [planar(B, C*(t+j), p) for j in range(n+1)]
    vand = M([[j**k for k in range(n+1)] for j in range(n+1)], p)
    table = vand.solve(M([[f[k] for k in range(n+1)] for f in values], p))
    coeff = [P([table[i, j] for j in range(n+1)], p) for i in range(n+1)]
    F = coeff[0]
    assert F == values[0] and F.degree() == n and F(2)*F(-2) != 0
    assert [d.degree() for d, _ in F.factor()[1]] == [n]
    unit = P([1], p)
    zero = P([], p)
    u = P([0, 1], p)

    def inv(f):
        g, a, _ = f.xgcd(F)
        assert g == unit and (f*a) % F == unit
        return a

    def conv(a, b, k):
        return sum((a[j]*b[k-j] for j in range(k+1)), zero) % F

    def insert(y):
        # Horner in y, with coefficients that are series in h.
        w = [zero]*len(y)
        for i in range(n, -1, -1):
            w = [conv(w, y, k) + P([coeff[k][i]], p) for k in range(len(y))]
        return w

    der = inv(F.derivative())
    y = [u]
    for k in range(1, n+1):
        err = insert(y+[zero])[k]
        y.append((-err*der) % F)
    assert insert(y) == [zero]*(n+1)
    scale = inv(4-u*u)
    ratio = [unit]+[(-conv(y, y, k)*scale) % F for k in range(1, n)]
    S = [unit]
    half = 1/R(2, p)
    for k in range(1, n):
        guess = S+[zero]
        sq = [conv(guess, guess, j) for j in range(k+1)]
        S.append(conv(ratio, sq, k)*(-half))
    sq = [conv(S, S, j) for j in range(n)]
    assert [conv(sq, ratio, j) for j in range(n)] == [unit]+[zero]*(n-1)
    yp = [j*y[j] for j in range(1, n+1)]
    columns = [conv(yp, S, j) for j in range(n)]
    d = M([[col[i] for col in columns] for i in range(n)], p).det()
    assert d != 0
    print('n', n, 'p', p, 'path root', E, 'jet determinant', d)


if __name__ == '__main__':
    for n in WITNESS:
        jet(n)
