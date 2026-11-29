"""Independent exact Dirichlet Green recurrence and physical clock profiles."""
from fractions import Fraction as F
from itertools import product
from math import cos, pi, sin
import argparse
import json
from pathlib import Path


def eye(m):
    return [[F(i == j) for j in range(m)] for i in range(m)]


def multiply(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def subtract(a, b):
    return [[x-y for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def solve(a, b):
    rows = [list(left) + list(right) for left, right in zip(a, b)]
    m = len(a)
    for i in range(m):
        pivot = next(j for j in range(i, m) if rows[j][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        v = rows[i][i]
        rows[i] = [x/v for x in rows[i]]
        for j in range(m):
            if j != i:
                v = rows[j][i]
                rows[j] = [x-v*y for x, y in zip(rows[j], rows[i])]
    return [row[m:] for row in rows]


def green(n, mass):
    """Solve block rows of the square-lattice Poisson problem with Dirichlet ends.

    P[i+1] = D P[i] - P[i-1]. Simultaneously solve every point source.
    Only P[m], of size m=n+1, needs elimination.
    """
    m = n + 1
    if not float(mass) > 2*cos(pi/(m+1)):
        raise ValueError("The single active-cell operator must be positive.")
    d = [[F(2*mass*(i == j) - (abs(i-j) == 1)) for j in range(m)] for i in range(m)]
    p = [eye(m), d]
    for i in range(1, m):
        p.append(subtract(multiply(d, p[i]), p[i-1]))
    # Dirichlet at the missing mth row fixes the first row for every source.
    right = [[p[m-1-u][j][v] for u, v in product(range(m), repeat=2)] for j in range(m)]
    curr = solve(p[m], right)
    zero = [[F(0)]*(m*m) for _ in range(m)]
    prev = zero
    all_rows = []
    for i in range(m):
        all_rows.extend(curr)
        following = subtract(multiply(d, curr), prev)
        for j in range(m):
            following[j][i*m+j] -= 1
        prev, curr = curr, following
    assert curr == zero
    assert all(all_rows[i][j] == all_rows[j][i] for i in range(m*m) for j in range(m*m))
    return all_rows


def actual_hopping(n, mass):
    r = green(n, mass)
    m = n+1
    source = n*m
    x = r[source]
    t = [[-2*sum(x[i*m+s] * r[i*m+s][u*m+j] * x[u*m+j]
                 for s, u in product(range(m), repeat=2))
          for j in range(n)] for i in range(n)]
    return t, -2*x[source]


def physical_profiles(n):
    """Enumerate physical one-bit words; identify swapped positions from letters."""
    m = n+1
    weights = [2/(m+1)*sin(pi*(j+1)/(m+1))**2 for j in range(m)]
    def words(i, j):
        return tuple(f"L{int(k == i)}" for k in range(j)) + ("W",) + tuple(
            f"R{int(k == i)}" for k in range(j, n))
    p, left, right = [0.]*n, [0.]*(n-1), [0.]*(n-1)
    for i, j in product(range(n), range(m)):
        word = words(i, j)
        p[i] += weights[j]*word.count("L1")
        for h in range(n):
            pair = word[h:h+2]
            if pair in (("L1", "L0"), ("R1", "R0")):
                after = word[:h] + pair[::-1] + word[h+2:]
                assert after == words(i+1, j)
                (left if pair[0] == "L1" else right)[i] += weights[j]
    return dict(clock_probabilities=weights, field_L=p, swap_L=left, swap_R=right,
                endpoint_probability_product=weights[0]*weights[n],
                gram_error=abs(sum(weights)-1))


def run(n, mass):
    t, k0 = actual_hopping(n, mass)
    profiles = physical_profiles(n)
    if n == 4:
        for label, integers in (("clock_probabilities", [1, 3, 4, 3, 1]),
                                ("field_L", [11, 8, 4, 1]), ("swap_L", [8, 4, 1]),
                                ("swap_R", [1, 4, 8])):
            assert max(abs(x-y/12) for x, y in zip(profiles[label], integers)) < 1e-14
    return dict(n=n, mass=str(mass), T=[[str(x) for x in row] for row in t],
                unit_port_zero_conversion_scalar=str(k0), **profiles)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", nargs="+", type=int, default=[3, 4])
    parser.add_argument("--mass", type=F, default=F(2))
    parser.add_argument("--reference-n3", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    records = [run(n, args.mass) for n in args.n]
    if args.reference_n3:
        reference = json.loads(args.reference_n3.read_text())
        record = next(x for x in records if x["n"] == 3)
        assert record["T"] == reference["T"]
        record["archived_n3_fractions_equal"] = True
    encoded = json.dumps(records, indent=2)+"\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")
