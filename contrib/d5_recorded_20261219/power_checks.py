"""Exact exponent arithmetic and short-block support checks for UNIFORM_POWERS."""
from collections import defaultdict
from fractions import Fraction as Q

from alternating import component
from gates import U, edges, put, regular
from neutral import FOUR


def powers(s, adjust):
    # All variables are exponents of M. Check both ends of each affine inequality.
    h, n, t = 3+s, 4+2*s, 5+3*s
    u = 6+5*s if adjust else 7+3*s
    alpha, beta, gamma = -h/2, (1-n)/2, (1+n)/2-u
    assert min(n-h, t-n, u-t) >= 1+s
    assert beta <= alpha
    assert max(1+n-t, 1+t-u, 1+h-n, 1+(n-u)/2, (1+h-n)/2) <= -s/2
    assert max(1+n-t, 1+t-u, 1+h-n, 1+(n-u)/2) <= -s
    # Exception with a long bare run.
    assert 1+h-n-1 <= -1-s
    assert 1+n-u <= -1-s
    assert 1+n-u+(t-u if adjust else 0) <= -2-s
    assert u+9*alpha <= -2-s
    assert max(t+(1-u-n)/2, (1+h-u)/2) <= (1-s)/2
    assert max(1+2*alpha, 1-h, 2+2*alpha-h) <= -2-s
    assert 2-h <= -1-s
    assert max(1+alpha, 1+(n-u)/2) <= -s
    assert Q(1, 2)+alpha <= -1-s/2
    assert max(Q(1, 2)+beta, 1-n/2, 2*beta+n/2, gamma+(1+u)/2+alpha) <= -1-s
    assert max(1+gamma, beta+(1+n)/2+gamma, 2*gamma+(1+u)/2) <= -2-s
    assert Q(-5, 2) <= -2-s
    print("s", s, "adjust", adjust, "U T0 N H", u, t, n, h)


def returns(max_length):
    # Enumerate regular inputs producing one output block between two bits.
    # With at most one interior bit removed, generate by restoring the input
    # pair between a regular suffix on the left and prefix on the right.
    good = {0: {""}, 1: set("ABW")}
    for length in range(2, max_length+1):
        good[length] = {x+y for x in good[length-1] for y in "ABW"
                        if regular("0"+x+y+"0")}
    out = defaultdict(int)
    for length in range(2, max_length+1):
        groups = defaultdict(lambda: defaultdict(int))
        for i in range(length-1):
            for left in good[i]:
                for right in good[length-i-2]:
                    for src in set(U) | {"AW", "WW"}:
                        x = "0" + left + src + right + "0"
                        if not regular(x):
                            continue
                        y = put(x, i+1, "AA" if src == "WW" else "BA")
                        if y[1:-1] in FOUR and src in ("WW", "AW"):
                            assert x == "0AWWB0" and src == "WW"
                        c = component(y, {"AB"})
                        if not c:
                            continue
                        key = min(c)
                        groups[key][x, src] += c[key]
        for base, rows in groups.items():
            c = component(base, {"AB"})
            if any(p == "BW" and regular(put(y, j, "0W"))
                   for y in c for j, p in edges(y)):
                for (x, src), weight in rows.items():
                    if weight:
                        assert src == "WW" and x == "0"+"W"*length+"0"
                        assert length >= 4 and length % 2 == 0
                        out[length] += 1
    assert set(out) == set(range(4, max_length+1, 2))
    print("third-fourth cross lengths", sorted(out))


if __name__ == "__main__":
    for adjust in (False, True):
        for s in (Q(0), Q(1, 2)):
            powers(s, adjust)
    returns(14)
