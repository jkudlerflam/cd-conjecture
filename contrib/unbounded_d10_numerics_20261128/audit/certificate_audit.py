"""Independent exact-Fraction audit of the source interval certificate.

The source implementation under test supplies interval coefficients. This
checker separately validates the trigonometric intervals with a longer
rational Taylor sum, independently transforms T_n(2u-1) directly to powers
of u, and certifies Bernstein hulls without rounded fixed-point arithmetic.
"""
from datetime import datetime, timezone
from fractions import Fraction as F
import hashlib
import importlib.util
import json
from math import comb, factorial
from pathlib import Path
import time

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / 'theory' / 'source_certificate.py'
spec = importlib.util.spec_from_file_location('certificate_under_test', SOURCE)
source = importlib.util.module_from_spec(spec)
spec.loader.exec_module(source)


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def scale(x, a):
    return (a * x[0], a * x[1]) if a >= 0 else (a * x[1], a * x[0])


def independent_pi():
    # Machin identity; adjacent alternating sums enclose each arctangent.
    def arctangent_inverse(k):
        total = F()
        for n in range(100):
            total += F((-1) ** n, (2 * n + 1) * k ** (2 * n + 1))
        next_total = total + F(1, 201 * k ** 201)
        return min(total, next_total), max(total, next_total)
    bounds = add(scale(arctangent_inverse(5), 16), scale(arctangent_inverse(239), -4))
    # Round only these endpoints outward, at 90 decimal places.
    Q = 10 ** 90
    return F((bounds[0] * Q).__floor__(), Q), F((bounds[1] * Q).__ceil__(), Q)


def independent_cospi(n, d, pi):
    angle = scale(pi, F(n, d))
    midpoint = (angle[0] + angle[1]) / 2
    radius = (angle[1] - angle[0]) / 2
    y = midpoint * midpoint
    value = F((-1) ** 69, factorial(138))
    for k in range(68, -1, -1):
        value = value * y + F((-1) ** k, factorial(2 * k))
    tail = abs(midpoint ** 140 / factorial(140))
    # |cos(x)-cos(midpoint)| <= |x-midpoint| and alternating remainder.
    return value - radius - tail, value + radius + tail


def trigonometric_audit():
    pi = independent_pi()
    assert F(source.PI.lo, source.SCALE) <= pi[0] <= pi[1] <= F(source.PI.hi, source.SCALE)
    tests = 0
    for d in (10, 11, 12):
        for n in range(1, d):
            expected = independent_cospi(n, d, pi)
            computed = source.cospi(n, d)
            assert F(computed.lo, source.SCALE) <= expected[0]
            assert expected[1] <= F(computed.hi, source.SCALE)
            tests += 1
    return dict(independent_rational_trigonometric_intervals=tests,
                pi_denominator_digits=90, cosine_polynomial_degree=138,
                all_contained_in_source_intervals=True)


def direct_bernstein(intervals):
    degree = len(intervals) - 1
    # Direct recurrence for T_n(2u-1); no intermediate polynomial in x.
    polynomials = [[1], [-1, 2]]
    for n in range(2, degree + 1):
        p = [0] * (n + 1)
        for j, c in enumerate(polynomials[-1]):
            p[j] -= 2 * c
            p[j + 1] += 4 * c
        for j, c in enumerate(polynomials[-2]):
            p[j] -= c
        polynomials.append(p)
    power = [(F(), F()) for _ in range(degree + 1)]
    for weight, polynomial in zip(intervals, polynomials):
        for k, coefficient in enumerate(polynomial):
            power[k] = add(power[k], scale(weight, coefficient))
    bernstein = []
    for k in range(degree + 1):
        b = (F(), F())
        for j in range(k + 1):
            b = add(b, scale(power[j], F(comb(k, j), comb(degree, j))))
        bernstein.append(b)
    return bernstein


def certify(intervals, lower, upper):
    active = [(direct_bernstein(intervals), 0)]
    leaves = []
    while active:
        row, depth = active.pop()
        bottom = min(x[0] for x in row)
        top = max(x[1] for x in row)
        if lower <= bottom and top <= upper:
            leaves.append((bottom, top, depth))
            continue
        assert depth < 24
        left, right = [row[0]], [row[-1]]
        while len(row) > 1:
            row = [scale(add(row[k], row[k + 1]), F(1, 2)) for k in range(len(row) - 1)]
            left.append(row[0])
            right.append(row[-1])
        active.extend(((left, depth + 1), (right[::-1], depth + 1)))
    return dict(bound=[str(lower), str(upper)], leaves=len(leaves),
                max_depth=max(x[2] for x in leaves),
                hull=[float(min(x[0] for x in leaves)), float(max(x[1] for x in leaves))])


def independently_check_retarded_boxes():
    """Re-certify every accepted q polynomial with exact rational arithmetic.

    Source code supplies the interval polynomials and covers [0,10000] by
    binary x boxes. Their construction and monotone endpoint argument are
    explicitly reviewed in AUDIT.md. This function uses a separate exact
    polynomial conversion/subdivision engine on every accepted box.
    """
    original = source.try_certify_lower
    checked = []
    def verify(coefficients, lower, max_depth=6):
        result = original(coefficients, lower, max_depth)
        if result is not None:
            rational_intervals = [(F(c.lo, source.SCALE), F(c.hi, source.SCALE))
                                  for c in coefficients]
            proof = certify(rational_intervals, F(lower), F(1000))
            assert proof['max_depth'] <= max_depth
            checked.append(proof)
        return result
    source.try_certify_lower = verify
    results = []
    try:
        for power in (1, 3):
            before = len(checked)
            result = source.retarded_kernel_certificate(power)
            independently_checked = checked[before:]
            assert len(independently_checked) == result['finite_x_boxes']
            # Independent tail using exact rational reciprocal endpoints.
            tail = F(-1024, 100000)
            for b, cap in ((9, F(306, 1000)), (11, F(224, 1000))):
                gap = source.clock_spectral_sources(b)[0][0]
                gap_lower = F(gap.lo, source.SCALE)
                tail -= cap / (1 + 10000 * gap_lower) ** power
            assert tail >= F(-11, 1000)
            results.append(dict(power=power, independently_recertified_boxes=len(independently_checked),
                                largest_q_depth=max(x['max_depth'] for x in independently_checked),
                                worst_q_lower_hull=min(x['hull'][0] for x in independently_checked),
                                independent_tail_lower=float(tail), source_result=result))
    finally:
        source.try_certify_lower = original
    return results


def as_intervals(reports):
    return [(F(int(c['lower_numerator']), int(c['denominator'])),
             F(int(c['upper_numerator']), int(c['denominator']))) for c in reports]


def main():
    start = time.perf_counter()
    trig = trigonometric_audit()
    generated = source.balanced_certificate()
    coefficients = as_intervals(generated['kernel_chebyshev_coefficients'])
    kernel = certify(coefficients, F(-107, 10000), F(-1, 100000))
    cross = as_intervals(generated['cross_coefficients'])
    assert all(c[0] > 0 for c in cross)
    clocks = []
    for b, cap in ((9, F(306, 1000)), (10, F(260, 1000)), (11, F(224, 1000))):
        _, f = source.sources(b)
        bounds = [(F(x.lo, source.SCALE), F(x.hi, source.SCALE)) for x in f]
        clocks.append(dict(b=b, certificate=certify(bounds, F(-1, 10**30), cap)))
    d = [b-a for a, b in zip(source.word_profile([10, 10]), source.word_profile([9, 11]))]
    self_coeff = source.autocorrelation_chebyshev(d)
    scalar_self = certify([(F(x.lo, source.SCALE), F(x.hi, source.SCALE)) for x in self_coeff],
                          F(-1, 10**30), F(1024, 100000))
    retarded = independently_check_retarded_boxes()
    result = dict(timestamp=datetime.now(timezone.utc).isoformat(),
                  checked_source=str(SOURCE.relative_to(HERE.parent)),
                  checked_source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
                  trigonometric_audit=trig, balanced_kernel=kernel,
                  strictly_positive_cross_coefficients=True,
                  smallest_cross_lower=float(min(c[0] for c in cross)),
                  individual_clock_caps=clocks, scalar_self_bound=scalar_self,
                  retarded_bounds=retarded, elapsed_seconds=time.perf_counter() - start,
                  scope='Independent rational interval and Bernstein implementation plus explicit source-formula review; the coefficient input is from the researcher certificate, separately checked against elementary contact matrices in source_kernel_audit.py.')
    (HERE / 'certificate_audit.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
