"""Rational certificates for the finite-g, order-lambda^2 one-body symbol.

The mass-two carrier walk is a signed copy of a rational square-grid
inverse. Construct its vacuum and one-payload return kernels from literal
two-token walks, endpoint ports and bit conversions. A norm enclosure
covers *all* omitted conversion orders. Descartes tests enclose the real
roots of the unknown exact determinant, including off-root intervals.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product
from math import atan, comb, isqrt, lcm
from pathlib import Path
from time import perf_counter
import hashlib
import json


ROOT = Path(__file__).resolve().parents[3]
N3 = ROOT / "contrib/unbounded_smaller_d_20261128/candidate_checks/exact_seed7_n3.json"
N4 = ROOT / "contrib/d7_larger_n_20261129/candidate4_initial.json"


def square_resolvent(n):
    s = n+1
    size = s*s
    aug = []
    for i in range(size):
        row = [F(4*(i == j)-(abs(i//s-j//s)+abs(i%s-j%s) == 1))
               for j in range(size)]
        aug.append(row+[F(i == j) for j in range(size)])
    for i in range(size):
        pivot = aug[i][i]
        assert pivot > 0
        aug[i] = [a/pivot for a in aug[i]]
        for j in range(size):
            if i != j and aug[j][i]:
                c = aug[j][i]
                aug[j] = [a-c*b for a, b in zip(aug[j], aug[i])]
    den = lcm(*(a.denominator for row in aug for a in row[size:]))
    integer = [[int(a*den) for a in row[size:]] for row in aug]
    for i in range(size):
        for j in range(size):
            restored = 4*integer[i][j]-sum(integer[k][j] for k in range(size)
                if abs(i//s-k//s)+abs(i%s-k%s) == 1)
            assert restored == den*(i == j)
    return den, integer


class Carrier:
    def __init__(self, n):
        self.n = n
        self.s = n+1
        self.size = self.s**2
        self.den, self.kernel = square_resolvent(n)
        self.gauges = {}

    def apply_r(self, vectors):
        """Multiply by den*R. For an A head remove its signed walk by a payload prefix parity."""
        result = {}
        for (heads, bits), vector in vectors.items():
            key = heads, bits
            if key not in self.gauges:
                gauge = []
                for i, j in product(range(self.s), repeat=2):
                    mask = (((1 << i)-1) if heads & 1 else 0)
                    if heads & 2:
                        mask |= ((1 << j)-1) << self.n
                    gauge.append((-1)**((bits & mask).bit_count()))
                self.gauges[key] = gauge
            g = self.gauges[key]
            rhs = [a*b for a, b in zip(g, vector)]
            result[key] = [sign*sum(a*b for a, b in zip(row, rhs))
                           for sign, row in zip(g, self.kernel)]
        return result

    def convert(self, vectors):
        """A R1 <-> B R0 acts only at the physical head's right neighbour."""
        out = {}
        for (heads, bits), vector in vectors.items():
            for r, value in enumerate(vector):
                if not value:
                    continue
                for cell, j in enumerate(divmod(r, self.s)):
                    if j == self.n:
                        continue
                    mask = 1 << (cell*self.n+j)
                    is_A = bool(heads & (1 << cell))
                    if bool(bits & mask) != is_A:
                        continue
                    dest = heads ^ (1 << cell), bits ^ mask
                    if dest not in out:
                        out[dest] = [0]*self.size
                    out[dest][r] += value
        return out

    def source(self, bits):
        index = self.n*self.s
        plus = [int(i == index) for i in range(self.size)]
        return {(2, bits): plus, (1, bits): [-v for v in plus]}

    def hopping(self):
        n, s, K = self.n, self.s, self.kernel
        x = [row[n*s] for row in K]
        return [[F(-2*sum(x[a]*K[a][b]*x[b] for a in range(i*s, (i+1)*s)
                          for b in range(j, s*s, s)), self.den**3)
                 for j in range(n)] for i in range(n)]

    def kernels(self, masks, order):
        cols = [self.source(bits) for bits in masks]
        def gram(left, right):
            return sum(a*b for key, v in left.items() if key in right
                       for a, b in zip(v, right[key]))
        for m in range(1, order+1):
            cols = [self.convert(self.apply_r(v)) for v in cols]
            image = [self.apply_r(v) for v in cols]
            scale = self.den**(2*m+1)
            k = [[F(-gram(v, rv), scale) for rv in image] for v in cols]
            assert all(k[i][j] == k[j][i] for i in range(len(k)) for j in range(i))
            yield k

    def coefficients(self, order):
        out = []
        for k in self.kernels([0]+[1 << i for i in range(2*self.n)], order):
            assert not any(k[0][1:])
            one = [[k[i][j]-(k[0][0] if i == j else 0) for j in range(1, len(k))]
                   for i in range(1, len(k))]
            out.append(one)
        n, leading = self.n, out[0]
        assert all(leading[i][j]+leading[i+n][j+n] == 0 for i in range(n) for j in range(n))
        assert [row[n:] for row in leading[:n]] == self.hopping()
        return out


def onsite_from_seed(n, seed):
    if n == 3:
        return [[(F(x), F(y)) for x, y in zip(rx, ry)]
                for rx, ry in zip(seed["M"]["real"], seed["M"]["imag"])]
    # v_j^2=2/6*sin^2((j+1)pi/6). Use the actual physical tree of fields and swaps.
    assert n == 4
    p = {k: F(v) for k, v in seed["physical_controls"].items()}
    weights = [F(x, 12) for x in (1, 3, 4, 3, 1)]
    m = [[(F(0), F(0)) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        m[i][i] = (p["mu"]+p["eta"]*sum(weights[i+1:]), F(0))
    for i in range(n-1):
        pl = sum(weights[i+2:])
        pr = sum(weights[:i+1])
        re = pl*p["Re_kappaL"]+pr*p["Re_kappaR"]
        im = pl*p["Im_kappaL"]+pr*p["Im_kappaR"]
        m[i][i+1], m[i+1][i] = (re, im), (re, -im)
    return m


def cmul(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def cadd(a, b):
    return a[0]+b[0], a[1]+b[1]


def pmul(a, b):
    out = [(0, 0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] = cadd(out[i+j], cmul(x, y))
    return out


def det_perms(n):
    for perm in permutations(range(n)):
        inv = sum(perm[i] > perm[j] for i in range(n) for j in range(i+1, n))
        yield perm, (-1)**inv


def pdet(entries):
    n = len(entries)
    degree = len(entries[0][0])-1
    out = [(0, 0)]*(degree*n+1)
    for p, sign in det_perms(n):
        v = [(sign, 0)]
        for i in range(n):
            v = pmul(v, entries[i][p[i]])
        out = [cadd(x, y) for x, y in zip(out, v)]
    assert all(im == 0 for _, im in out)
    return [re for re, _ in out]


def matrix_data(n, m, coeffs, g):
    h = [[sum(g**(2*j)*c[a][b] for j, c in enumerate(coeffs))
          for b in range(2*n)] for a in range(2*n)]
    onsite = [[(m[a][b][0]+h[a][b]+h[a+n][b+n], m[a][b][1])
               for b in range(n)] for a in range(n)]
    t = [row[n:] for row in h[:n]]
    den = lcm(*(x.denominator for row in onsite for pair in row for x in pair),
              *(x.denominator for row in t for x in row))
    matrix = [[(int(re*den), int(im*den)) for re, im in row] for row in onsite]
    ti = [[int(x*den) for x in row] for row in t]
    pieces = [[[(matrix[a][b][0]+ti[a][b]+ti[b][a], matrix[a][b][1]),
                (0, 2*(ti[a][b]-ti[b][a])),
                (matrix[a][b][0]-ti[a][b]-ti[b][a], matrix[a][b][1])]
               for b in range(n)] for a in range(n)]
    P = pdet(pieces)
    assert P[-1]
    # For complex |q|=1 bound the analytic polynomial matrix in operator norm
    # using absolute row/column sums of each power's coefficient matrix.
    bounds = []
    for k in range(3):
        row_max = max(sum(abs(x)+abs(y) for x, y in (pieces[i][j][k] for j in range(n)))
                      for i in range(n))
        col_max = max(sum(abs(x)+abs(y) for x, y in (pieces[i][j][k] for i in range(n)))
                      for j in range(n))
        bounds.append(F(max(row_max, col_max), den))
    return P, den, sum(bounds), pieces


def homogeneous(poly, q):
    d = len(poly)-1
    return sum(p*q.numerator**j*q.denominator**(d-j) for j, p in enumerate(poly))


def root_boxes(poly):
    """Guess real-root intervals cheaply; the separate Descartes check proves completeness."""
    grid = [F(-128), F(-32), F(-16)]+[F(j, 32) for j in range(-256, 257)]+[F(16), F(32), F(128)]
    values = [homogeneous(poly, x) for x in grid]
    assert all(values)
    boxes = []
    for i in range(len(grid)-1):
        if values[i]*values[i+1] >= 0:
            continue
        a, b = grid[i], grid[i+1]
        sign = values[i] > 0
        for _ in range(76):
            mid = (a+b)/2
            v = homogeneous(poly, mid)
            assert v
            if (v > 0) == sign:
                a = mid
            else:
                b = mid
        boxes.append((a, b))
    return boxes


def interval_columns(a, b, degree):
    """Integer basis for (Cx+D)^degree p((Ax+B)/(Cx+D)) on q in (a,b)."""
    an, ad = (-1, 0) if a is None else (a.numerator, a.denominator)
    bn, bd = (1, 0) if b is None else (b.numerator, b.denominator)
    columns = []
    for j in range(degree+1):
        left = [comb(j, i)*an**(j-i)*bn**i for i in range(j+1)]
        right = [comb(degree-j, i)*ad**(degree-j-i)*bd**i for i in range(degree-j+1)]
        col = [0]*(degree+1)
        for i, x in enumerate(left):
            for k, y in enumerate(right):
                col[i+k] += x*y
        columns.append(col)
    return columns


def sign_variations(P, scaled_error, a, b):
    columns = interval_columns(a, b, len(P)-1)
    signs = []
    for row in zip(*columns):
        v = sum(x*c for x, c in zip(row, P))
        err = sum(abs(x) for x in row)*scaled_error
        if abs(v) <= err:
            return None
        signs.append(v > 0)
    return sum(x != y for x, y in zip(signs, signs[1:]))


def certify_intervals(P, scaled_error, boxes, radius=F(1, 10**6)):
    """Guarantee each proposed box contains one simple real root, with none elsewhere."""
    # Fixed-width rational boxes keep the exact sign margins away from zero.
    centers = [(a+b)/2 for a, b in boxes]
    assert 0 < radius <= 1
    grid = radius/100
    boxes = [(round(c/grid)*grid-radius, round(c/grid)*grid+radius) for c in centers]
    assert all(a < b for a, b in boxes)
    assert all(right < next_left for (_, right), (next_left, _) in zip(boxes, boxes[1:]))
    points = [None]+[v for ab in boxes for v in ab]+[None]
    if len(points) == 2:
        points.insert(1, F(0))
    leaf_counts = []
    def split(a, b, expect, depth):
        variations = sign_variations(P, scaled_error, a, b)
        if variations == expect:
            return 1
        if depth >= 15 or expect != 0:
            raise ArithmeticError(f"Descartes uncertainty on {a}..{b}, expected {expect}, got {variations}")
        if a is None:
            c = b-max(F(1), abs(b))
        elif b is None:
            c = a+max(F(1), abs(a))
        else:
            c = (a+b)/2
        return split(a, c, 0, depth+1)+split(c, b, 0, depth+1)
    for i in range(len(points)-1):
        wanted = int(bool(boxes) and i % 2 == 1)
        leaf_counts.append(split(points[i], points[i+1], wanted, 0))
    assert abs(P[-1]) > scaled_error  # k=pi
    return boxes, leaf_counts


def unit(q):
    return (1-q*q)/(1+q*q), 2*q/(1+q*q)


def pair_chord(boxes):
    if len(boxes) < 2:
        return None
    phases = [unit((a+b)/2) for a, b in boxes]
    radii = [b-a for a, b in boxes]
    pairs = list(combinations_with_replacement(range(len(phases)), 2))
    products = [cmul(phases[i], phases[j]) for i, j in pairs]
    errors = [radii[i]+radii[j] for i, j in pairs]
    bounds = []
    scale = 10**18
    for i, j in combinations(range(len(pairs)), 2):
        d2 = sum((products[i][k]-products[j][k])**2 for k in (0, 1))
        lower = F(isqrt(d2.numerator*scale**2//d2.denominator), scale)
        bounds.append(lower-errors[i]-errors[j])
    return min(bounds)


def diag(n, coeffs, m, g, gap_lower):
    order = len(coeffs)
    assert 2*abs(g) < gap_lower
    P, den, matrix_bound, pieces = matrix_data(n, m, coeffs, g)
    # A >= gap_lower, ||C|| <= 2, ||S|| = sqrt(2). Every omitted piece
    # is negative semidefinite, so subtracting its vacuum scalar costs
    # at most (not twice) this bound in the one-payload block.
    tail = 2*g**(2*order)*(2/gap_lower)**(2*order+2)/(gap_lower-2*abs(g))
    # At |q|=1 the unnormalized matrix perturbation has norm <=12*tail.
    # Hadamard expansion then Cauchy's coefficient bound encloses every
    # coefficient of the true real determinant, including the leading one.
    p_error = (matrix_bound+12*tail)**n-matrix_bound**n
    boxes = root_boxes(P)
    checked, leaves = certify_intervals(P, p_error*den**n, boxes)
    chord = pair_chord(checked)
    approx = [(a+b)/2 for a, b in boxes]
    slopes = []
    # d(det h)/dk divided by tr(adj h) at a simple eigenvalue zero.
    for q in approx:
        A, B = q.numerator, q.denominator
        D = A*A+B*B
        given = [[[(sum(x[0]*v for x, v in zip(cell, (B*B, A*B, A*A))),
                    sum(x[1]*v for x, v in zip(cell, (B*B, A*B, A*A))))]
                  for cell in row] for row in pieces]
        adjtrace = sum(pdet([[given[a][b] for b in range(n) if b != j]
                             for a in range(n) if a != j])[0] for j in range(n))
        dp = [j*v for j, v in enumerate(P) if j]
        physical_derivative = F(D*homogeneous(dp, q)-2*n*A*homogeneous(P, q),
                                2*B*D*den*adjtrace)
        slopes.append(float(physical_derivative))
    out = dict(g=str(g), retained_even_kernel_order=2*order,
               certified_real_root_count=len(checked),
               t_boxes=[[str(a), str(b)] for a, b in checked],
               root_k_truncated_approx=[2*atan(float(t)) for t in approx],
               eigenvalue_slopes_truncated_approx=slopes,
               minimum_pair_chord_strict_lower_bound=str(chord) if chord is not None else None,
               minimum_pair_chord_lower_decimal=float(chord) if chord is not None else None,
               one_body_local_tail_upper=float(tail), bloch_tail_upper=float(2*tail),
               determinant_coefficient_error_upper=float(p_error), descartes_leaf_counts=leaves,
               no_pi_root=True)
    if g == 0:
        assert len(checked) == 2*n
    return out


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    config = json.loads(args.input.read_text())
    started = perf_counter()
    results = []
    for case in config["cases"]:
        n = case["n"]
        seed_path = N3 if n == 3 else N4
        seed = json.loads(seed_path.read_text())
        carrier = Carrier(n)
        coeffs = carrier.coefficients(case["orders"])
        m = onsite_from_seed(n, seed)
        baseline = None
        rows = []
        for gvalue in case["g"]:
            g = F(gvalue)
            row = diag(n, coeffs, m, g, F(3, 4) if n == 3 else F(1, 2))
            if baseline is None:
                assert g == 0
                baseline = row["root_k_truncated_approx"]
            if len(row["root_k_truncated_approx"]) == len(baseline):
                row["largest_momentum_drift_truncated_approx"] = max(abs(x-y) for x, y in
                    zip(baseline, row["root_k_truncated_approx"]))
            print(n, g, row["certified_real_root_count"], row["minimum_pair_chord_lower_decimal"],
                  "max drift", row.get("largest_momentum_drift_truncated_approx"), flush=True)
            rows.append(row)
        results.append(dict(n=n, charge_sectors=[0, 2], rational_grid_inverse_den=carrier.den,
                            seed=str(seed_path.relative_to(ROOT)),
                            seed_sha256=hashlib.sha256(seed_path.read_bytes()).hexdigest(),
                            K4_one_body_max_row_sum=float(max(sum(map(abs, row)) for row in coeffs[1])),
                            K4_one_body=[[str(v) for v in row] for row in coeffs[1]], rows=rows))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(dict(scope="Exact finite-g coefficient of lambda^2, "
                        "vacuum-normal-ordered one-body part only. Root k/slope figures in tau units "
                        "are reported for the exact rational truncation separately from certified "
                        "all-g-orders intervals/counts. No full microscopic spectral assertion.",
                        cases=results, elapsed_seconds=perf_counter()-started,
                        source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),
                        indent=2)+"\n")


if __name__ == "__main__":
    main()
