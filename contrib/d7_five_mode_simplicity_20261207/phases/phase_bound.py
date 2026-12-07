"""Bound ten-root phase choices at the published real background, with Arb.

The global screen compactifies the phase plane and tests coefficient
inequalities necessary for ten unit roots. The optional local Bernstein
screen uses the same physical Fourier enclosures to count roots.
"""
import argparse
from collections import Counter
from fractions import Fraction
import json
from math import comb
from pathlib import Path

from flint import acb, arb, ctx

from phase_plane import center, phase_terms


def rational(x):
    return arb(x.numerator) / x.denominator


def interval(lo, hi):
    return rational(lo).union(rational(hi))


def degree(j):
    return min(6, 7-j)


def binomial(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def bounds(j):
    # If P=GQ with G having ten unit roots, Q is self-inversive, so its
    # quartic coefficients satisfy |q4|=1 and |q3|=|q1|. Inverting G
    # at infinity bounds q1 by |P1|+10 and q2 by |P2|+10|P1|+55.
    # The last 55 is the degree-two complete symmetric polynomial bound.
    m = 7-j
    b2 = binomial(10, m-2)
    b1 = binomial(10, m-1) + binomial(10, m-3)
    b0 = binomial(10, m) + binomial(10, m-4)
    return b2, b1+10*b2, b0+10*b1+55*b2


def powers(x):
    return [x**i for i in range(7)]


def coefficients(tables, h, x, y):
    hs, xs, ys = map(powers, (h,x,y))
    fourier = []
    for j, terms in enumerate(tables):
        re, im = arb(0), arb(0)
        for a,b,c in terms:
            val = c * xs[a] * ys[b] * hs[degree(j)-a-b]
            if (a+b) % 2:
                im += val
            else:
                re += val
        fourier.append(acb(re, im))
    return fourier, hs


def vieta(f, hs):
    for j in (4,3,2,1,0):
        cap = sum(mult*abs(f[r])*hs[degree(j)-degree(r)]
                  for r, mult in zip((5,6,7),bounds(j)))
        if abs(f[j]) > cap:
            return str(j)
    return None


def cayley_maps():
    """Each 15-vector multiplies (F0, Re F1, Im F1,... Re F7, Im F7)."""
    basis = [[0]*15 for _ in range(15)]
    for j in range(8):
        # (1+i*q)^(2j) (1+q^2)^(7-j)
        for a in range(2*j+1):
            for b in range(8-j):
                p = a+2*b
                weight = (1 if j == 0 else 2)*comb(2*j,a)*comb(7-j,b)
                idx = 0 if j == 0 else 2*j - (a % 2 == 0)
                sign = (1,-1,-1,1)[a % 4]
                basis[p][idx] += sign*weight
    return [[[arb(v*orientation**i)/comb(14,i) for v in row]
             for i,row in enumerate(basis)] for orientation in (-1,1)]


def variations_upper(values):
    # For any coefficients whose interval contains zero, both signs are
    # allowed. Replacing a true prefix or suffix of zeros by alternating
    # signs also counts its endpoint root with its full multiplicity.
    minus = plus = 0
    for index, v in enumerate(values):
        new_minus = max(minus, plus + (index != 0)) if not v > 0 else -100
        new_plus = max(plus, minus + (index != 0)) if not v < 0 else -100
        minus, plus = new_minus, new_plus
    return max(minus, plus)


def split(values):
    left, right = [values[0]], [values[-1]]
    while len(values) > 1:
        values = [(a+b)/2 for a,b in zip(values, values[1:])]
        left.append(values[0])
        right.append(values[-1])
    return left, right[::-1]


def count_bound(values, depth):
    variations = variations_upper(values)
    if variations < 2 or not depth:
        return variations
    left, right = split(values)
    return min(variations,count_bound(left,depth-1) + count_bound(right,depth-1))


def descartes(f, maps, depth, phase=None):
    if phase is not None:
        f = [z*phase**j for j,z in enumerate(f)]
    v = [f[0].real] + [component for z in f[1:] for component in (z.real,z.imag)]
    return sum(count_bound([sum(p*t for p,t in zip(row,v)) for row in half], depth)
               for half in maps)


def cover(tables, maps, chart, initial, inside, max_depth, angle_depth, local_scale,
          coefficient_screen=vieta):
    stack = [(initial, 0)]
    leaves = Counter()
    max_level = 0
    volume = Fraction(0)
    while stack:
        (a,b,c,d), depth = stack.pop()
        max_level = max(max_level, depth)
        first, second = interval(a,b), interval(c,d)
        if chart == "center":
            h, x, y = arb(1), first, second
        else:
            h = first
            x, y = (arb(1), second) if chart == "left" else (second, arb(1))
        label = None
        if chart == "center" and b <= inside[0] and max(abs(c), abs(d)) <= inside[1]:
            label = "retained_window"
        else:
            fourier, hs = coefficients(tables, h, x, y)
            harmonic = coefficient_screen(fourier, hs)
            if harmonic is not None:
                label = "Vieta F" + harmonic
            elif chart == "center" and max(b,abs(c),abs(d)) <= local_scale:
                count = descartes(fourier, maps, angle_depth)
                if count >= 10:
                    # A double root at an angular subdivision boundary
                    # can be counted from both sides. Rotate the chart.
                    count = min(count,descartes(fourier,maps,angle_depth,acb(3,4)/5))
                if count < 10:
                    label = "Descartes at most " + str(count)
        if label:
            leaves[label] += 1
            volume += Fraction(1,2**depth)
            continue
        if depth >= max_depth:
            raise ArithmeticError(f"unresolved {chart} rectangle {(a,b,c,d)} at depth {depth}")
        if b-a >= d-c:
            m = (a+b)/2
            children = [(a,m,c,d), (m,b,c,d)]
        else:
            m = (c+d)/2
            children = [(a,b,c,m), (a,b,m,d)]
        stack.extend((child, depth+1) for child in children)
    assert volume == 1
    return dict(maximum_depth=max_level, leaves_by_test=dict(sorted(leaves.items())),
                volume_fraction=str(volume))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--left", default="5e-9", type=Fraction)
    parser.add_argument("--right", default="3e-8", type=Fraction)
    parser.add_argument("--local-scale", default="0.00001", type=Fraction)
    parser.add_argument("--bits", type=int, default=320)
    parser.add_argument("--max-depth", type=int, default=110)
    parser.add_argument("--angle-depth", type=int, default=4)
    parser.add_argument("--charts", nargs="+", default=["left","right","center"])
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    ctx.prec = args.bits
    data = center()
    terms = phase_terms(data)
    tables = [[(a,b,v) for (r,a,b),v in terms.items() if r == j] for j in range(8)]
    maps = cayley_maps()
    records = {}
    initial = tuple(map(Fraction, (0,1,-1,1)))
    for chart in args.charts:
        records[chart] = cover(tables,maps,chart,initial,(args.left,args.right),
                               args.max_depth,args.angle_depth,args.local_scale)
    result = {"published_background_with_two_free_imaginary_swaps": data,
              "bits": ctx.prec, "retained_abs_Im_kappaL_at_most": str(args.left),
              "retained_abs_Im_kappaR_at_most": str(args.right),
              "local_Descartes_screen_below": str(args.local_scale),
              "maximum_angular_subdivision_depth": args.angle_depth,
              "projective_charts": records}
    out = json.dumps(result,indent=2) + "\n"
    if args.output:
        args.output.write_text(out)
    else:
        print(out,end="")


if __name__ == "__main__":
    main()
