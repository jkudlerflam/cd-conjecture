"""Rational root, physical velocity and unordered-pair audit for the n=4 candidate.

Compute the Bloch determinant as the *real Pfaffian* of its complex
realification times the symplectic form. The input is the physical controls.
"""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
import json
from math import atan, gcd, isqrt, lcm
from pathlib import Path
from green_audit import actual_hopping, solve


def physical_matrices(candidate):
    n = candidate["n"]
    if n != 4:
        raise ValueError("The exact clock probabilities here use n=4.")
    # Normalized path-5 Dirichlet sine wave at pi/6.
    w = [F(i, 12) for i in [1, 3, 4, 3, 1]]
    u = {key: F(value) for key, value in candidate["physical_controls"].items()}
    mr, mi = ([[F(0) for _ in range(n)] for _ in range(n)] for _ in range(2))
    for i in range(n):
        mr[i][i] = u["mu"]+u["eta"]*sum(w[i+1:])
        if i+1 < n:
            ell, rr = sum(w[i+2:]), sum(w[:i+1])
            mr[i][i+1] = mr[i+1][i] = u["Re_kappaL"]*ell + u["Re_kappaR"]*rr
            mi[i][i+1] = u["Im_kappaL"]*ell + u["Im_kappaR"]*rr
            mi[i+1][i] = -mi[i][i+1]
    hopping, _ = actual_hopping(n, F(candidate["carrier_mass"]))
    return mr, mi, hopping


def scalar_and_shift_derivative(a, n):
    # For Hermitian X=A+iB, J*rho(X)=[B,A;-A,B] is real skew-symmetric.
    # pf(J*rho(X))=pf(J)det_C(X), by unitary diagonalization.
    @lru_cache(maxsize=None)
    def pf(indices):
        if not indices:
            return 1
        i, rest = indices[0], indices[1:]
        return sum((-1)**s * a[i][j] * pf(rest[:s]+rest[s+1:])
                   for s, j in enumerate(rest) if a[i][j])
    full = tuple(range(2*n))
    value = pf(full)
    # The identity shift adds x J. Only the n matrix units J[i,n+i] enter.
    derivative = sum((-1)**(n+1)*pf(tuple(j for j in full if j not in (i, n+i)))
                     for i in range(n))
    sign = (-1)**(n*(n-1)//2)
    return sign*value, sign*derivative


def polynomials(real, imag, hopping):
    n = len(real)
    scale = lcm(*(v.denominator for mat in [real, imag, hopping] for row in mat for v in row))
    mr, mi, t = ([[int(scale*x) for x in row] for row in a] for a in [real, imag, hopping])
    values = []
    for u in range(2*n+1):
        a = [[(1+u*u)*mr[i][j]+(1-u*u)*(t[i][j]+t[j][i]) for j in range(n)] for i in range(n)]
        b = [[(1+u*u)*mi[i][j]+2*u*(t[i][j]-t[j][i]) for j in range(n)] for i in range(n)]
        skew = [b[i]+a[i] for i in range(n)] + [[-v for v in a[i]]+b[i] for i in range(n)]
        values.append(list(map(F, scalar_and_shift_derivative(skew, n))))
    nodes = [[F(u**k) for k in range(2*n+1)] for u in range(2*n+1)]
    p, q = zip(*solve(nodes, values))
    assert all(x.denominator == 1 for x in p+q) and q[-1] == q[-2] == 0
    return [int(x) for x in p], [int(x) for x in q[:-2]], scale


def evalp(p, x):
    result = F(0)
    for c in reversed(p):
        result = result*x+c
    return result


def evalbox(p, x):
    a, b = F(0), F(0)
    for c in reversed(p):
        values = [s*v for s in (a, b) for v in x]
        a, b = min(values)+c, max(values)+c
    return a, b


def unit_circle(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def lower_sqrt(x, places=24):
    mul = 10**places
    return F(isqrt((x*mul*mul).numerator//(x*mul*mul).denominator), mul)


def sturm(p):
    """Exact distinct root count on the full real line, for a nonzero leading term."""
    sequence = [p, [k*p[k] for k in range(1, len(p))]]
    while len(sequence[-1]) > 1:
        a, b = list(map(F, sequence[-2])), sequence[-1]
        while len(a) >= len(b):
            factor = a[-1]/b[-1]
            offset = len(a)-len(b)
            for i, x in enumerate(b):
                a[offset+i] -= factor*x
            while a and not a[-1]:
                a.pop()
        if not a:
            break
        common = lcm(*(x.denominator for x in a))
        primitive = [-int(x*common) for x in a]
        divisor = gcd(*primitive)
        sequence.append([c//divisor for c in primitive])
    def variations(sign):
        signs = [int(c[-1]*sign**(len(c)-1) > 0) for c in sequence]
        return sum(a != b for a, b in zip(signs, signs[1:]))
    return variations(-1)-variations(1), len(sequence[-1])-1


def band_audit(real, imag, hopping):
    n = len(real)
    p, q, scale = polynomials(real, imag, hopping)
    assert p[-1] != 0
    pts = [F(i, 32) for i in range(-512, 513)]
    signs = [evalp(p, u) for u in pts]
    assert all(signs), "Handle an exact grid root separately."
    boxes = []
    for lo, hi, flo, fhi in zip(pts, pts[1:], signs, signs[1:]):
        if flo*fhi > 0:
            continue
        for _ in range(64):
            mid = (lo+hi)/2
            fm = evalp(p, mid)
            assert fm
            if flo*fm < 0:
                hi, fhi = mid, fm
            else:
                lo, flo = mid, fm
        boxes.append((lo, hi))
    dp = [k*p[k] for k in range(1, len(p))]
    speeds = []
    centers, widths = [], []
    for box in boxes:
        dr, sr = evalbox(dp, box), evalbox(q, box)
        assert dr[0]*dr[1] > 0 and sr[0]*sr[1] > 0
        # P'=2*scale*branch_slope*partial_x det(N+xI), N=scale*(1+t²)h.
        quotients = [a/(2*scale*b) for a in dr for b in sr]
        speeds.append((min(quotients), max(quotients)))
        centers.append(unit_circle(sum(box)/2))
        widths.append(box[1]-box[0])  # sup |z'(t)| <= 2
    pairs = []
    for i, j in combinations_with_replacement(range(len(boxes)), 2):
        a, b = centers[i]
        c, d = centers[j]
        pairs.append((a*c-b*d, b*c+a*d, widths[i]+widths[j]))
    chord = min((lower_sqrt((a-c)**2+(b-d)**2)-r-s
                 for (a,b,r),(c,d,s) in combinations(pairs, 2)), default=F(0))
    root_count, gcd_degree = sturm(p)
    assert len(boxes) == root_count, "The fixed grid needs refinement or extension."
    return dict(degree=len(p)-1, root_count=len(boxes), all_roots_accounted_for=True,
                sturm_real_roots=root_count, gcd_degree=gcd_degree,
                tangent_boxes=[[str(a), str(b)] for a, b in boxes],
                momentum=[2*atan(float((a+b)/2)) for a, b in boxes],
                speed_intervals=[[str(a), str(b)] for a, b in speeds],
                speed_midpoints=[float((a+b)/2) for a, b in speeds],
                min_abs_speed_lower=float(min((min(abs(a), abs(b)) for a, b in speeds),
                                              default=F(0))),
                pair_count=len(pairs), pair_chord_lower_exact=str(chord),
                pair_chord_lower=float(chord), polynomial=p,
                identity_shift_derivative=q, common_denominator=scale)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    candidate = json.loads(args.candidate.read_text())
    result = band_audit(*physical_matrices(candidate))
    assert result["all_roots_accounted_for"] and result["pair_chord_lower"] > .019
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(result["root_count"], result["pair_count"], result["pair_chord_lower"],
          result["min_abs_speed_lower"])
