"""Exact six-root certificate for d=7, n=3, unchanged physical monomials.

The two physical swaps have independent complex coefficients.  The weak
diagonal controls are only mu N + eta N_L.  There is no WR1 readout here.
All proof arithmetic is Fraction/integer arithmetic; decimal diagnostics
are explicitly separate.  This certifies a leading quadratic symbol,
not a microscopic central charge or an arbitrary-n family.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations
import json
import math
from pathlib import Path
import time


def inverse(a):
    n = len(a)
    b = [[F(a[i][j]) for j in range(n)]+[F(i == j) for j in range(n)] for i in range(n)]
    for i in range(n):
        pivot = next(j for j in range(i, n) if b[j][i])
        b[i], b[pivot] = b[pivot], b[i]
        v = b[i][i]
        b[i] = [x/v for x in b[i]]
        for j in range(n):
            if i != j and b[j][i]:
                v = b[j][i]
                b[j] = [x-v*y for x, y in zip(b[j], b[i])]
    return [row[n:] for row in b]


def scalar_hopping():
    n, s = 3, 4
    h = [[F(2*(i == j)-(abs(i-j) == 1)) for j in range(s)] for i in range(s)]
    a = [[h[i//s][j//s]*(i%s == j%s)+(i//s == j//s)*h[i%s][j%s]
          for j in range(s*s)] for i in range(s*s)]
    r = inverse(a)
    for i in range(s*s):
        for j in range(s*s):
            assert sum(a[i][k]*r[k][j] for k in range(s*s)) == (i == j)
    source = n*s
    x = [row[source] for row in r]
    return [[-2*sum(x[a]*r[a][b]*x[b] for a in range(s*s) if a//s == i
                    for b in range(s*s) if b%s == j) for j in range(n)] for i in range(n)]


def cadd(a, b):
    return a[0]+b[0], a[1]+b[1]


def cmul(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def polymul(a, b):
    out = [(F(0), F(0)) for _ in range(len(a)+len(b)-1)]
    for i, aa in enumerate(a):
        for j, bb in enumerate(b):
            out[i+j] = cadd(out[i+j], cmul(aa, bb))
    return out


def determinant_polynomial(T, M):
    # h(k)=M+T exp(ik)+T^T exp(-ik), t=tan(k/2).
    # P(t)=det[(1+t²)h(k)] has degree at most six.
    a = [[[(M[i][j][0]+T[i][j]+T[j][i], M[i][j][1]),
            (F(0), 2*(T[i][j]-T[j][i])),
            (M[i][j][0]-T[i][j]-T[j][i], M[i][j][1])]
          for j in range(3)] for i in range(3)]
    total = [(F(0), F(0))]*7
    for perm in permutations(range(3)):
        inversions = sum(perm[i] > perm[j] for i in range(3) for j in range(i+1, 3))
        term = [(F((-1)**inversions), F(0))]
        for i in range(3):
            term = polymul(term, a[i][perm[i]])
        total = [cadd(x, y) for x, y in zip(total, term)]
    assert all(im == 0 for _, im in total)
    p = [re for re, _ in total]
    assert p[-1] != 0
    return p


def eval_poly(p, t):
    out = F(0)
    for c in reversed(p):
        out = out*t+c
    return out


def interval_mul(a, b):
    products = [x*y for x in a for y in b]
    return min(products), max(products)


def interval_poly(p, t):
    out = (F(0), F(0))
    for c in reversed(p):
        out = interval_mul(out, t)
        out = out[0]+c, out[1]+c
    return out


def bisect(p, a, b, iterations=56):
    fa, fb = eval_poly(p, a), eval_poly(p, b)
    assert fa*fb < 0
    for _ in range(iterations):
        middle = (a+b)/2
        fm = eval_poly(p, middle)
        assert fm != 0, 'An exact rational root needs a separate endpoint handling.'
        if fa*fm < 0:
            b, fb = middle, fm
        else:
            a, fa = middle, fm
    return a, b


def unit_circle(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def sqrt_lower(x, digits=18):
    scale = 10**digits
    return F(math.isqrt(x.numerator*scale*scale//x.denominator), scale)


def pair_margin_for_brackets(brackets):
    centres = [unit_circle((a+b)/2) for a,b in brackets]
    radii = [b-a for a,b in brackets]
    pairs = list(combinations_with_replacement(range(len(brackets)), 2))
    pc = [cmul(centres[i], centres[j]) for i,j in pairs]
    pr = [radii[i]+radii[j] for i,j in pairs]
    return min(sqrt_lower(sum((pc[i][k]-pc[j][k])**2 for k in (0,1)))-pr[i]-pr[j]
               for i in range(len(pairs)) for j in range(i))


def main():
    started = time.monotonic()
    T = scalar_hopping()
    alpha, beta = F(-33668, 10**6), F(8456, 10**6)
    b0, b1 = (F(-22573, 10**6), F(2, 10**6)), (F(12062, 10**6), F(4, 10**6))
    zero = (F(0), F(0))
    M = [[(alpha+beta, F(0)), b0, zero],
         [(b0[0], -b0[1]), (alpha, F(0)), b1],
         [zero, (b1[0], -b1[1]), (alpha-beta, F(0))]]
    p = determinant_polynomial(T, M)
    brackets = [(F(-229,100),F(-228,100)), (F(-101,100),F(-1)),
                (F(-264,1000),F(-263,1000)), (F(256,1000),F(258,1000)),
                (F(918,1000),F(919,1000)), (F(265,100),F(266,100))]
    signs = [[int(math.copysign(1, eval_poly(p, x))) for x in interval] for interval in brackets]
    assert all(a*b == -1 for a, b in signs)
    assert all(brackets[i][1] < brackets[i+1][0] for i in range(5))
    refined = [bisect(p, a, b) for a, b in brackets]
    centres = [unit_circle((a+b)/2) for a, b in refined]
    radii = [b-a for a, b in refined]  # |z'(t)| <= 2, half-width=(b-a)/2.
    root_margin = min(sqrt_lower(sum((centres[i][k]-centres[j][k])**2 for k in (0, 1)))
                      -radii[i]-radii[j] for i in range(6) for j in range(i))
    pairs = list(combinations_with_replacement(range(6), 2))
    pc = [cmul(centres[i], centres[j]) for i, j in pairs]
    pr = [radii[i]+radii[j] for i, j in pairs]
    pair_margin = min(sqrt_lower(sum((pc[i][k]-pc[j][k])**2 for k in (0, 1)))-pr[i]-pr[j]
                      for i in range(len(pairs)) for j in range(i))
    assert root_margin > 0 and pair_margin > 0
    dp = [(i+1)*p[i+1] for i in range(6)]
    mnorm = max(sum(abs(re)+abs(im) for re, im in row) for row in M)
    tnorm = max(max(sum(abs(x) for x in row) for row in T),
                max(sum(abs(T[i][j]) for i in range(3)) for j in range(3)))
    hnorm = mnorm+2*tnorm
    robust_brackets = [(F(-2289,1000),F(-2288,1000)), (F(-1007,1000),F(-1006,1000)),
                       (F(-264,1000),F(-263,1000)), (F(256,1000),F(258,1000)),
                       (F(918,1000),F(919,1000)), (F(2657,1000),F(2658,1000))]
    assert all(eval_poly(p,a)*eval_poly(p,b)<0 for a,b in robust_brackets)
    endpoint_det_margin = min(abs(eval_poly(p,x))/(1+x*x)**3
                              for bracket in robust_brackets for x in bracket)
    robust_pair_margin = pair_margin_for_brackets(robust_brackets)
    assert robust_pair_margin > 0
    # Independent perturbations of mu, eta, Re/Im kappaL/R by <=eps:
    # diagonal changes <=2eps; each off-diagonal change <=2eps;
    # hence ||delta M||_2 <=||delta M||_infinity <=6eps.
    # Weyl plus product expansion bounds |det(H+E)-det(H)| by
    # (||H||+||E||)^3-||H||^3 at every fixed momentum.
    for power in range(10, 21):
        epsilon = F(1, 10**power)
        enorm = 6*epsilon
        det_change = (hnorm+enorm)**3-hnorm**3
        if det_change < endpoint_det_margin:
            break
    else:
        raise AssertionError('No prescribed conservative control box passed.')
    velocity_bounds = []
    for a, b in refined:
        lo, hi = interval_poly(dp, (a, b))
        assert lo*hi > 0
        dp_lower = min(abs(lo), abs(hi))
        t2 = max(a*a, b*b)
        velocity_bounds.append(dp_lower/(2*(1+t2)**2*hnorm**2))
    assert min(velocity_bounds) > 0
    sq5 = math.sqrt(5)
    u = (5-sq5)/20
    eta = float(beta)*(5-sq5)
    mu = float(alpha)-eta/2
    b0c, b1c = complex(*map(float, b0)), complex(*map(float, b1))
    kl = (.5*b0c-u*b1c)/(.25-u*u)
    kr = (.5*b1c-u*b0c)/(.25-u*u)
    result = dict(
        physical_dimension=7, payload_flavours=3, carrier_vertices=4, scalar_mass=2,
        physical_controls='mu N + eta N_L; independent complex LL/RR swaps kappaL,kappaR; no WR1 readout',
        T=[[str(x) for x in row] for row in T],
        M=dict(real=[[str(re) for re, im in row] for row in M],
               imag=[[str(im) for re, im in row] for row in M]),
        physical_controls_exact=dict(alpha=str(alpha), beta=str(beta), u='(5-sqrt(5))/20',
            eta='beta*(5-sqrt(5))', mu='alpha-eta/2',
            kappaL='((1/2)*M01-u*M12)/(1/4-u^2)', kappaR='((1/2)*M12-u*M01)/(1/4-u^2)'),
        physical_controls_decimal=dict(mu=mu, eta=eta, kappaL=[kl.real,kl.imag], kappaR=[kr.real,kr.imag]),
        polynomial_coefficients_low_to_high=[str(x) for x in p],
        polynomial_degree=6, coarse_t_brackets=[[str(x) for x in pair] for pair in brackets],
        coarse_endpoint_signs=signs,
        refined_t_brackets=[[str(x) for x in pair] for pair in refined],
        proof='Six disjoint strict sign changes exhaust degree six, hence exactly six simple real roots; leading coefficient excludes k=pi.',
        root_chord_lower_bound=str(root_margin), root_chord_lower_bound_decimal=float(root_margin),
        pair_sum_count=len(pairs), pair_sum_chord_lower_bound=str(pair_margin),
        pair_sum_chord_lower_bound_decimal=float(pair_margin),
        physical_velocity_lower_bound=str(min(velocity_bounds)),
        physical_velocity_lower_bound_decimal=float(min(velocity_bounds)),
        physical_velocity_unit='lambda^2 alpha_clock^4 g^2 in unit cell lattice momentum',
        six_real_control_box=dict(
            controls=['mu','eta','Re(kappaL)','Im(kappaL)','Re(kappaR)','Im(kappaR)'],
            independent_absolute_halfwidth=str(epsilon),
            halfwidth_decimal=float(epsilon),
            t_brackets=[[str(x) for x in pair] for pair in robust_brackets],
            nominal_endpoint_determinant_margin=str(endpoint_det_margin),
            determinant_perturbation_upper_bound=str(det_change),
            pair_sum_chord_lower_bound=str(robust_pair_margin),
            pair_sum_chord_lower_bound_decimal=float(robust_pair_margin),
            conclusion='Every point in this box has six simple roots and distinct pair sums in the leading symbol, with scalar carrier mass fixed at two.',
            limitation='This is a conservative sufficient box, not a necessary tuning width or a finite-coupling microscopic certificate.'),
        k_decimal=[2*math.atan(float((a+b)/2)) for a,b in refined],
        scope='Exact finite leading-band certificate, separately matched to literal full-Fock coefficients. Higher-order stability, finite-coupling ground-sector selection and arbitrary-n remain open.',
        author='OpenAI Codex worker gpt-6-astra, reasoning max; independent audit recorded separately.',
        elapsed_seconds=time.monotonic()-started)
    dest = Path(__file__).with_suffix('.json')
    dest.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
