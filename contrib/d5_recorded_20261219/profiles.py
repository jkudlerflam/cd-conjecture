"""Check (19)-(21) over Q[x] directly from the two signed terminal inverses."""

from flint import fmpq_poly as P

x = P([0, 1])


def plus(*args):
    return [sum(row, P()) for row in zip(*args)]


def times(first, *args):
    a = first
    for b in args:
        a = [sum((a[k]*b[j-k] for k in range(j+1)), P()) for j in range(5)]
    return a


def jet(*args):
    return [P(v) for v in args]+[P() for _ in range(5-len(args))]


def signed(n, near, far):
    A, B = jet(-1, 0, -1), jet(1, 0, -1)
    a = jet(x, far)
    old, d = jet(1), times(a, a)
    vec = []
    for i in range(n):
        z = jet(x, near if i == n-1 else 0)
        vec.append(times(jet(0, -2), a))
        a, old, d = (plus(times(z, d), times(A, a)), d,
                     plus(times(z, z, d), times(jet(2), z, A, a),
                          times(B, B, old)))
    f = jet(1)
    for j in reversed(range(n)):
        vec[j] = times(f, vec[j])
        f = times(f, B)
    return d, vec


def normalized(n, near):
    dp, vp = signed(n, near, 2)
    dm, vm = signed(n, near, 0)
    a, b, c = times(dp, dm)[:3]
    den = 4*a**3
    out = []
    for p, m in zip(vp, vm):
        z0, z1, r, s, t = plus(times(p, dm), times(jet(-1), m, dp))
        assert not z0 and not z1
        out.append((r*a*a, (s*a-r*b)*a, t*a*a-s*a*b+r*(b*b-a*c)))
    if not near:
        out.reverse()
    return out, den


def check(n):
    ell = 2*n+2
    lft, den = normalized(n, 2)
    rgt, den2 = normalized(n, 0)
    assert den == den2
    U = [P(1), x]
    while len(U) <= n+1:
        U.append(x*U[-1]-U[-2])
    scale = den//(U[n+1]**3)
    assert scale*U[n+1]**3 == den
    zero = (U[n+1]+2*U[n-1])*scale
    for j in range(n//2):
        h = 2*j+1-n
        outcomes = []
        for rows in (lft, rgt):
            def even(i, k):
                return (rows[i][k]+rows[~i][k])/2

            E = lambda k: even(0, k) if not j else (even(j, k)-even(j-1, k))/2
            O = lambda k: (rows[j][k+1]-rows[~j][k+1])/2
            assert rows[j][0] == rows[~j][0]
            assert E(0) == (zero if not j else U[n-1-2*j]*scale)
            assert O(0) == U[n-2-2*j]*scale
            outcomes.append((E(1), O(1)))
        (le, lo), (re, ro) = outcomes
        e = 2*j+2 if j else 0
        assert (le-re).degree() <= den.degree()-ell-e+1
        err = lo-ro-2*h*zero
        d = den.degree()-ell-2
        assert err.degree() == d
        assert err[d] == 8*h*den.leading_coefficient()
        assert err[d-1] == 0


if __name__ == '__main__':
    for n in range(2, 65, 2):
        check(n)
    print('Both row limits and both derivative estimates exact at every even n=2..64')
