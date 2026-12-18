"""Rigorous real-root brackets, finite controls and arithmetic independence."""
from functools import reduce
import sys
from flint import fmpq as Q, ctx, arb, arb_mat
from finite import base, exact

# Only transfer-matrix helpers are shared. The input matrix comes from this folder.
sys.path.extend((str(base), str(base.parent/'d7_all_even_20261218')))
from certify import polynomial, isolate, minimum_gap, speed, open_window
from centers import reduced, irreducible


def certify(n, w, R, exponent, rounded, gap_lower, p, q):
    rho, xi = Q(1, 32), Q(1, 256)
    u = Q(1, 2**exponent)
    h = R**2
    T, F, nu, slope, margin, loss, f0, scale = exact(n, w, R, rho, xi)
    delta = abs(Q(rounded, 10**12)-nu)+Q(1, 10**12)
    cost = R*nu+slope
    dimer = R*(R**2+w**2)/(2*h**2)
    drift_s, drift_c = 3*R*delta/(n+3), n*R*delta/(n+3)
    surplus = min(slope-drift_s, margin-2*loss-drift_s, cost-drift_c,
                  f0-2*(cost+drift_c)-2*loss, f0-cost-drift_c-dimer-2*loss)
    assert surplus > 0 and nu > delta and loss >= 0
    print(f'n={n}, w={w}, R={R}, u=2^-{exponent}, nu=({rounded}+/-1)/10^12')
    print('selection margin in tau/R units', arb(surplus).str(12))
    pol = polynomial(T, u)
    roots = isolate(pol, grid=16384)
    assert len(roots) == n
    angles = [(x/2).acos() for x in roots]
    gap = minimum_gap(angles)
    assert gap > gap_lower
    print(f'{2*n} simple crossings, {2*n*n+1} sums, minimum radians', gap.str(12))
    determinant = arb_mat(T).det()
    rates = [speed(T, u, k, pol, determinant) for k in angles]
    print('absolute speeds in cells per band time, min and max',
          reduce(arb.min, rates).str(12), reduce(arb.max, rates).str(12))
    vand = arb_mat([[(arb(i)-n//2)**j for j in range(n+1)] for i in range(n+1)]).inv()
    radii = [open_window(T, u, k, arb(gap_lower)/10, vand) for k in angles]
    radius = reduce(arb.min, radii)
    assert radius >= arb(2)**-24
    print('relative u radius', radius.str(12))
    f, g = reduced(T, u, p), reduced(T, u, q)
    assert f.degree() == n and g.degree() == n-1
    irreducible(f, p)
    print(f'irreducible mod {p}, degree {n-1} mod {q}')
    for k, v in zip(angles, rates):
        print(k.str(16), v.str(12))
    sys.stdout.flush()


if __name__ == '__main__':
    ctx.prec = 1280
    certify(12, Q(1, 2), Q(2**25), 142, 157612, Q(38, 100000), 197, 67)
    print()
    certify(16, Q(1, 8), Q(2**26), 235, 80262, Q(63, 1000000), 73, 15461)
    print()
    certify(20, Q(1, 32), Q(2**27), 359, 40906, Q(67, 1000000), 199, 277)
