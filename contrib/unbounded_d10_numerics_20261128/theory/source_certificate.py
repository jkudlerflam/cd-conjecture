"""Rational interval certificate for the original d=10 balanced defect.

No many-body solve, external package, numerical optimizer, or assumed bath
bound is used. All interval endpoints are integers divided by SCALE.
The optional output JSON is a report; rerunning performs the certification.
Author/AI assistance: OpenAI Codex, GPT-6 Astra, reasoning max, 2026-11-28.
"""

from functools import cache
from fractions import Fraction
from math import comb
from pathlib import Path
import argparse
import json
import time


SCALE = 10**70


def ceildiv(a, b):
    return -((-a) // b)


class I:
    """Fixed-denominator outward-rounded interval arithmetic."""

    def __init__(self, lo, hi=None):
        self.lo = int(lo)
        self.hi = int(lo if hi is None else hi)
        assert self.lo <= self.hi

    @staticmethod
    def exact(x):
        x = Fraction(x)
        return I(x.numerator * SCALE // x.denominator,
                 ceildiv(x.numerator * SCALE, x.denominator))

    def __add__(self, other):
        other = other if isinstance(other, I) else I.exact(other)
        return I(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other if isinstance(other, I) else -Fraction(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        other = other if isinstance(other, I) else I.exact(other)
        products = [a * b for a in (self.lo, self.hi)
                    for b in (other.lo, other.hi)]
        return I(min(products) // SCALE, ceildiv(max(products), SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        assert isinstance(other, int) and other > 0
        return I(self.lo // other, ceildiv(self.hi, other))

    def square(self):
        products = [self.lo * self.lo, self.hi * self.hi]
        lo = 0 if self.lo <= 0 <= self.hi else min(products)
        return I(lo // SCALE, ceildiv(max(products), SCALE))

    def reciprocal(self):
        assert self.lo > 0
        return I(SCALE*SCALE // self.hi, ceildiv(SCALE*SCALE, self.lo))

    def report(self):
        return dict(lower_numerator=str(self.lo),
                    upper_numerator=str(self.hi), denominator=str(SCALE),
                    lower=self.lo / SCALE, upper=self.hi / SCALE)


def atan_enclosure(inverse, terms):
    value = sum((Fraction((-1)**k, (2*k + 1)*inverse**(2*k + 1))
                 for k in range(terms)), Fraction())
    adjacent = value + Fraction((-1)**terms,
                                (2*terms + 1)*inverse**(2*terms + 1))
    lo, hi = min(value, adjacent), max(value, adjacent)
    return I(lo.numerator*SCALE // lo.denominator,
             ceildiv(hi.numerator*SCALE, hi.denominator))


PI = 16*atan_enclosure(5, 80) - 4*atan_enclosure(239, 30)


@cache
def cospi(numerator, denominator):
    # Reduce by evenness and 2-periodicity to an angle in [0, pi].
    residue = numerator % (2*denominator)
    if residue > denominator:
        residue = 2*denominator - residue
    if residue == 0:
        return I.exact(1)
    if residue == denominator:
        return I.exact(-1)
    angle = PI * residue / denominator
    angle_sq = angle.square()
    term = I.exact(1)
    total = term
    for k in range(1, 60):
        term = -(term * angle_sq) / ((2*k - 1)*(2*k))
        total = total + term
    # Pointwise alternating-series error is bounded by the next term.
    next_term = -(term * angle_sq) / (119*120)
    error = max(abs(next_term.lo), abs(next_term.hi))
    return I(total.lo-error, total.hi+error)


NU = 2*cospi(1, 11) + 10*(cospi(1, 10)-cospi(1, 12))


@cache
def sources(b):
    """Return means a_s, s=-1,...,b-1, and Chebyshev F_b coefficients."""
    v_sq = [(1-cospi(2*(r+1), b+1))/(b+1) for r in range(b)]
    adjacent = [(cospi(1, b+1)-cospi(2*r+3, b+1))/(b+1)
                for r in range(b-1)]
    a = [NU*v_sq[0]/2]
    a.extend(NU*(v_sq[r]+v_sq[r+1])/2-2*adjacent[r]
             for r in range(b-1))
    a.append(NU*v_sq[-1]/2)
    epsilon = NU-2*cospi(1, b+1)
    slope = 2*(1-cospi(2, b+1))*(b-1)/(b+1)
    f = [-value for value in autocorrelation_chebyshev(a)]
    f[0] = f[0] + (epsilon.square()+slope)/2
    f[1] = f[1] + (epsilon.square()-slope)/2
    return a, f


def autocorrelation_chebyshev(a):
    return [sum((a[s]*a[s+k] for s in range(len(a)-k)), I.exact(0))
            * (1 if k == 0 else 2) for k in range(len(a))]


def word_profile(word):
    out = [I.exact(0) for _ in range(sum(word)+1)]
    start = 0
    for b in word:
        for j, value in enumerate(sources(b)[0]):
            out[start+j] = out[start+j]+value
        start += b
    return out


def chebyshev_to_bernstein(coefficients):
    """P(x) on [-1,1] -> Bernstein coefficients on u=(x+1)/2."""
    degree = len(coefficients)-1
    polynomials = [[1], [0, 1]]
    for k in range(2, degree+1):
        p = [0]+[2*v for v in polynomials[-1]]
        for j, value in enumerate(polynomials[-2]):
            p[j] -= value
        polynomials.append(p)
    power = [I.exact(0) for _ in range(degree+1)]
    for c, p in zip(coefficients, polynomials):
        for j, value in enumerate(p):
            power[j] = power[j]+value*c
    shifted = [sum((power[j]*comb(j,k)*2**k*(-1)**(j-k)
                    for j in range(k, degree+1)), I.exact(0))
               for k in range(degree+1)]
    return [sum((shifted[j]*comb(k,j)/comb(degree,j)
                 for j in range(k+1)), I.exact(0))
            for k in range(degree+1)]


def split_bernstein(coefficients):
    row = coefficients
    left, right = [row[0]], [row[-1]]
    while len(row) > 1:
        row = [(row[j]+row[j+1])/2 for j in range(len(row)-1)]
        left.append(row[0])
        right.append(row[-1])
    return left, right[::-1]


def certify_polynomial(coefficients, lower, upper):
    lower, upper = I.exact(lower), I.exact(upper)
    pending = [(chebyshev_to_bernstein(coefficients), 0)]
    leaves, maximum_depth = [], 0
    while pending:
        coefficients, depth = pending.pop()
        lo, hi = min(c.lo for c in coefficients), max(c.hi for c in coefficients)
        if lo >= lower.hi and hi <= upper.lo:
            leaves.append((lo, hi))
            maximum_depth = max(maximum_depth, depth)
        else:
            assert depth < 24, "Requested bound not certified by subdivision"
            left, right = split_bernstein(coefficients)
            pending.extend([(left, depth+1), (right, depth+1)])
    return dict(proved_interval=dict(lower=lower.report(), upper=upper.report()),
                enclosing_leaf_hull=I(min(a for a, _ in leaves),
                                     max(b for _, b in leaves)).report(),
                leaves=len(leaves), maximum_bisection_depth=maximum_depth)


def balanced_certificate():
    a = word_profile([10, 10])
    b = word_profile([9, 11])
    d = [y-x for x, y in zip(a, b)]
    kernel = [-v for v in autocorrelation_chebyshev(d)]
    for length, count in [(10, 2), (9, -1), (11, -1)]:
        for k, value in enumerate(sources(length)[1]):
            kernel[k] = kernel[k]+count*value
    proof = certify_polynomial(kernel, Fraction(-107, 10000), Fraction(-1, 100000))
    p = list(sources(10)[0][:-1])
    p[0] = p[0]+sources(10)[0][-1]
    cross = [-sum((d[j]*p[k]*cospi(2*r*(j-k), 10)
                   for j in range(len(d)) for k in range(10)), I.exact(0))/5
             for r in range(10)]
    assert all(c.lo > 0 for c in cross)
    source_sum = sum(d, I.exact(0))
    # q=0 clock contributions vanish, giving K(0)=-Delta^2.
    at_zero = sum(kernel, I.exact(0))
    expected = -source_sum.square()
    assert max(at_zero.lo, expected.lo) <= min(at_zero.hi, expected.hi)
    scalar_self = certify_polynomial(autocorrelation_chebyshev(d),
                                     Fraction(-1, 10**30), Fraction(1024, 100000))
    return dict(word_A=[10, 10], word_B=[9, 11],
                selector=NU.report(), source_sum=source_sum.report(),
                kernel_certificate=proof, cross_coefficients=[c.report() for c in cross],
                sum_cross_coefficients=sum(cross, I.exact(0)).report(),
                scalar_self_bound=scalar_self,
                kernel_at_zero=at_zero.report(),
                kernel_chebyshev_coefficients=[c.report() for c in kernel])


def clock_maximum_certificates():
    # Bounds use the closed F_b identity and preserve positivity of the
    # individual physical clock sources. No signed cancellation is used.
    out = []
    for b, cap in [(9, Fraction(306,1000)),
                   (10, Fraction(260,1000)), (11, Fraction(224,1000))]:
        a, f = sources(b)
        # Numerical roundoff in exact F(0)=0 need not prove nonnegativity:
        # it follows analytically from F(q)=||sum exp(iqs) xi_s||^2.
        proof = certify_polynomial(f, Fraction(-1,10**30), cap)
        out.append(dict(b=b, cap=float(cap), upper_bound_proof=proof))
    return out


@cache
def clock_spectral_sources(b):
    """Off-diagonal clock source powers, no eigenvector square roots."""
    out = []
    for mode in range(2, b+1):
        diagonal = [(cospi((mode-1)*(r+1), b+1)
                     - cospi((mode+1)*(r+1), b+1))/(b+1)
                    for r in range(b)]
        z = [NU*diagonal[0]/2]
        for r in range(b-1):
            offdiag = (cospi(mode*(r+1)-(r+2), b+1)
                       - cospi(mode*(r+1)+(r+2), b+1)
                       + cospi(mode*(r+2)-(r+1), b+1)
                       - cospi(mode*(r+2)+(r+1), b+1))/(b+1)
            z.append(NU*(diagonal[r]+diagonal[r+1])/2-offdiag)
        z.append(NU*diagonal[-1]/2)
        gap = 2*(cospi(1, b+1)-cospi(mode, b+1))
        assert gap.lo > 0
        out.append((gap, autocorrelation_chebyshev(z)))
    # Completeness check against the independently derived closed F_b.
    f = sources(b)[1]
    for k, value in enumerate(f):
        spectral_sum = sum((weights[k] for _, weights in out), I.exact(0))
        assert max(value.lo, spectral_sum.lo) <= min(value.hi, spectral_sum.hi)
    return out


def try_certify_lower(coefficients, lower, max_depth=6):
    """Bound a polynomial, allowing failure so the outer x box can split."""
    target = I.exact(lower).hi
    pending = [(chebyshev_to_bernstein(coefficients), 0)]
    worst, leaves, depth_used = None, 0, 0
    while pending:
        row, depth = pending.pop()
        lo = min(c.lo for c in row)
        if lo >= target:
            worst = lo if worst is None else min(worst, lo)
            leaves += 1
            depth_used = max(depth_used, depth)
            continue
        if depth == max_depth or row[0].hi < target or row[-1].hi < target:
            return None
        left, right = split_bernstein(row)
        pending.extend([(left, depth+1), (right, depth+1)])
    return dict(lower_numerator=worst, q_leaves=leaves, q_depth=depth_used)


def retarded_kernel_certificate(power):
    """Uniform q and x>=0 bound for energy (p=1) or curvature (p=3).

    For an x interval, every positive removed-clock term is evaluated at
    the upper endpoint and every negative inserted-clock term at the lower
    endpoint. Positivity of each spectral weight makes that a lower bound.
    """
    assert power in (1, 3)
    d = [b-a for a, b in zip(word_profile([10, 10]), word_profile([9, 11]))]
    negative_self = [-c for c in autocorrelation_chebyshev(d)]
    limit = Fraction(-11, 1000)
    cutoff = 10000
    # For x>=cutoff discard both positive removed-clock terms and use
    # the certified individual-clock caps with each minimum clock gap.
    tail_lower = -I.exact(Fraction(1024, 100000))
    for b, cap in [(9, Fraction(306, 1000)), (11, Fraction(224, 1000))]:
        gap = clock_spectral_sources(b)[0][0]
        damping = (1+cutoff*gap).reciprocal()
        if power == 3:
            damping = damping*damping*damping
        tail_lower = tail_lower-cap*damping
    assert tail_lower.lo >= I.exact(limit).hi
    pending = [(Fraction(0), Fraction(cutoff), 0)]
    boxes, q_leaves, depth_x, depth_q = [], 0, 0, 0
    while pending:
        xmin, xmax, depth = pending.pop()
        polynomial = list(negative_self)
        for b, count, x in [(10, 2, xmax), (9, -1, xmin), (11, -1, xmin)]:
            for gap, weights in clock_spectral_sources(b):
                damping = (1+I.exact(x)*gap).reciprocal()
                if power == 3:
                    damping = damping*damping*damping
                for k, weight in enumerate(weights):
                    polynomial[k] = polynomial[k]+count*damping*weight
        proof = try_certify_lower(polynomial, limit)
        if proof is None:
            assert depth < 30, 'Retarded kernel lower bound not certified'
            middle = (xmin+xmax)/2
            pending.extend([(xmin, middle, depth+1), (middle, xmax, depth+1)])
        else:
            boxes.append((xmin, xmax, proof['lower_numerator']))
            q_leaves += proof['q_leaves']
            depth_x, depth_q = max(depth_x, depth), max(depth_q, proof['q_depth'])
    return dict(power=power, bound=float(limit), x_tail_starts=cutoff,
                tail_lower=tail_lower.report(), finite_x_boxes=len(boxes),
                total_q_leaves=q_leaves, maximum_x_depth=depth_x,
                maximum_q_depth=depth_q,
                finite_x_lower_hull=I(min(v for _, _, v in boxes)).report())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    start = time.perf_counter()
    result = dict(arithmetic='outward-rounded rational intervals',
                  denominator=str(SCALE), pi_enclosure=PI.report(),
                  balanced=balanced_certificate(),
                  individual_clock_bounds=clock_maximum_certificates(),
                  retarded_balanced_bounds=[retarded_kernel_certificate(p) for p in (1, 3)])
    result['seconds'] = time.perf_counter()-start
    if args.output:
        args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(dict(seconds=result['seconds'],
                         kernel=result['balanced']['kernel_certificate'],
                         all_cross_coefficients_strictly_positive=True,
                         retarded_bounds=result['retarded_balanced_bounds'],
                         clock_caps=[(c['b'],c['cap'])
                                     for c in result['individual_clock_bounds']]), indent=2))


if __name__ == '__main__':
    main()
