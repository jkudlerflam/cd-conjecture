"""Rigorous checks at finite controls via real ball arithmetic (python-flint 0.9)."""
from functools import reduce
from itertools import combinations_with_replacement
from flint import acb, acb_mat, arb, arb_mat, arb_poly, ctx, fmpq as Q
from finite import exact


def polynomial(T, u):
    # For even n the Laurent determinant is reciprocal. Interpolate in
    # x=z+1/z at n+1 distinct positive rational z.
    n = T.nrows()
    assert n % 2 == 0
    a = arb_mat(T)
    j = arb_mat([[int(k == i+1)-int(i == k+1) for k in range(n)] for i in range(n)])
    points = [arb(2)+arb(i)/n for i in range(n+1)]
    values = [(a*z-a.transpose()/z+j*arb(u)).det() for z in points]
    coeff = arb_mat([[(z+1/z)**k for k in range(n+1)] for z in points]).solve(
        arb_mat(n+1, 1, values))
    return arb_poly([coeff[k, 0]/coeff[n, 0] for k in range(n+1)])


def isolate(p, grid=8192):
    def sign(y):
        if y > 0:
            return 1
        if y < 0:
            return -1
        raise ValueError('uncertain sign')
    last = arb(-2)
    s = sign(p(last))
    roots = []
    for i in range(1, grid+1):
        x = -2 + 4*arb(i)/grid
        y = sign(p(x))
        if y != s:
            l, r = last, x
            for _ in range(200):
                mid = (l+r)/2
                if sign(p(mid)) == s:
                    l = mid
                else:
                    r = mid
            roots.append(l.union(r))
        last, s = x, y
    return roots


def minimum_gap(angles):
    n = len(angles)
    k = angles + [-r for r in angles]
    # Sort sums. Include the identity once, not n times.
    sums = [arb(0)]
    for i, j in combinations_with_replacement(range(2*n), 2):
        if i+n == j:
            continue
        a = k[i]+k[j]
        assert a > 0 or a < 0
        sums.append(a if a > 0 else a+2*arb.pi())
    sums.sort(key=float)
    gaps = [b-a for a, b in zip(sums, sums[1:]+[2*arb.pi()])]
    assert all(gap > 0 for gap in gaps)
    assert len(sums) == 2*n*n+1
    return reduce(arb.min, gaps)


def matrix(T, u, k):
    n = T.nrows()
    z = acb(k.cos(), k.sin())
    return acb_mat([[z*T[i, j]-z.conjugate()*T[j, i]
                     + u*(int(i+1 == j)-int(j+1 == i))
                     for j in range(n)] for i in range(n)])


def speed(T, u, k, p, det):
    # S= i(zT-z^-1 T^t+uJ) and quasiparticle symbol 2S.
    # d(det S)/dk = eigenvalue slope times the trace of the adjugate.
    n = T.nrows()
    A = matrix(T, u, k)
    tr = acb(0)
    for i in range(n):
        others = [r for r in range(n) if r != i]
        tr += acb_mat([[A[r, c] for c in others] for r in others]).det()
    num = 4*abs(det*p.derivative()(2*k.cos())*k.sin())
    assert abs(tr) > 0 and num > 0
    return num/abs(tr)


def open_window(T, u, k, radius, vandermonde):
    # Interpolate the determinant in y where u' = u(1+y). Preserve
    # opposite signs at the two fixed bracket ends by a triangle bound.
    n = T.nrows()
    safe = arb(1)
    signs = []
    for direction in (-1, 1):
        # Check that the two exact dyadic points strictly bracket k.
        angle = k + direction*radius
        angle = angle.mid()
        assert angle > 0 and angle < arb.pi()
        assert direction*(angle-k) > 0
        assert abs(angle-k) < radius*arb('1.01')
        A = matrix(T, arb(u), angle)
        vals = []
        for j in range(n+1):
            B = acb_mat(A)
            v = arb(u)*(j-n//2)
            for i in range(n-1):
                B[i, i+1] += v
                B[i+1, i] -= v
            det = B.det()
            assert det.imag.contains(0)
            vals.append(det.real)
        coeff = vandermonde*arb_mat(n+1, 1, vals)
        c = coeff[0, 0]
        assert c > 0 or c < 0
        signs.append(c > 0)
        for _ in range(100):
            if abs(c) > sum(abs(coeff[j, 0])*safe**j for j in range(1, n+1)):
                break
            safe /= 2
        else:
            raise ValueError('control interval failed')
    assert signs[0] != signs[1]
    return safe


def certify(n, w, R, rho, xi, u, chosen_nu, nu_radius, gap_lower):
    T, F, nu, margin, loss, _ = exact(n, w, R, rho, xi)
    assert margin > 2*loss >= 0
    drift = abs(nu-chosen_nu)+nu_radius
    c = (margin-2*loss)/R-drift/(n+3)
    assert c > 0 and F > chosen_nu+nu_radius
    print(f'n={n} w={w} R={R} xi={xi} rho={rho} u={u}')
    print(f'nu={chosen_nu} +/- {nu_radius} scalar surplus={arb(c).str(10)}')
    p = polynomial(T, u)
    roots = isolate(p)
    assert len(roots) == n
    angles = [(x/2).acos() for x in roots]
    gap = minimum_gap(angles)
    assert gap > gap_lower
    det = arb_mat(T).det()
    velocities = [speed(T, u, k, p, det) for k in angles]
    print(f'{2*n} simple phases, {2*n*n+1} sums, minimum radians', gap.str(10))
    print('minimum/maximum absolute speed in cell units / tau',
          reduce(arb.min, velocities).str(10), reduce(arb.max, velocities).str(10))
    J = arb_mat([[(arb(i)-n//2)**j for j in range(n+1)] for i in range(n+1)]).inv()
    safe = reduce(arb.min, (open_window(T, u, k, arb(gap_lower)/10, J) for k in angles))
    print('certified relative u radius', safe.str(10))
    assert safe >= arb(2)**-16
    for k, v in zip(angles, velocities):
        print(k.str(16), v.str(12))


if __name__ == '__main__':
    ctx.prec = 768
    certify(14, Q(1, 2), Q(2**22), Q(1, 8), Q(1, 128), Q(1, 2**180),
            Q(1145, 10**9), Q(1, 10**9), Q(2, 10000))
    print()
    certify(16, Q(1, 4), Q(2**23), Q(1, 10), Q(1, 128), Q(1, 2**229),
            Q(704, 10**9), Q(2, 10**10), Q(16, 100000))
