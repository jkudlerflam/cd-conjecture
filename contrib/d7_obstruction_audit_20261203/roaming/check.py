"""Exact order-g^2 audit of the published n=2 roaming pilot and its continuous Bloch gap."""

from collections import defaultdict

from flint import fmpq, fmpq_mat, fmpq_poly


def geometry_walk(n):
    """Unsigned walk on typed strings with two ordered heads and fixed outer walls."""
    start = "R"*n + "L"*n + "HH" + "R"*n
    states = [start]
    index = {start: 0}
    edges = []
    rules = {"HR": ("LH", "RH"), "LH": ("HR",), "RH": ("HR",)}
    for i, state in enumerate(states):
        for p in range(len(state)-1):
            for new_pair in rules.get(state[p:p+2], ()):
                other = state[:p] + new_pair + state[p+2:]
                if "LR" in other:
                    continue
                if other not in index:
                    index[other] = len(states)
                    states.append(other)
                edges.append((i, index[other]))
    h = fmpq_mat(len(states), len(states))
    for i, state in enumerate(states):
        h[i, i] = 12 + 10*state.count("L")  # two charges of energy 6
    for i, j in edges:
        h[i, j] -= 1
    assert h == h.transpose()
    assert all(h[i, i] > sum(abs(h[i, j]) for j in range(len(states)) if i != j)
               for i in range(len(states)))
    return states, h


def parity(heads, occupied, left_counts):
    """Gauge that removes the sign when an A head walks across an occupied bit."""
    return (-1)**sum(bit < left for head, left in zip(heads, left_counts)
                     if head == "A" for bit in occupied)


def direct_coefficient(states, resolvent, gauge):
    n = 2
    size = len(states)
    # The two heads preserve their order. Each bit preserves its position in the
    # data subsequence. Only a conversion can change a head species or a bit.
    payloads = [()] + [(bit,) for bit in range(3*n)]
    left_counts = []
    convertible = []
    for state in states:
        sites = [i for i, letter in enumerate(state) if letter == "H"]
        left_counts.append(tuple(site - j for j, site in enumerate(sites)))
        convertible.append([j for j, site in enumerate(sites) if site > 0 and state[site-1] == "R"])
    converted = defaultdict(lambda: fmpq_mat(size, len(payloads)))
    for column, occupied in enumerate(payloads):
        for heads, port in (("AB", -1), ("BA", 1)):
            injection = port * gauge(heads, occupied, left_counts[0])
            for row, left in enumerate(left_counts):
                for head_index in convertible[row]:
                    bit_index = left[head_index] - 1
                    if heads[head_index] == "A" and bit_index in occupied:
                        new_head = "B"
                        new_bits = tuple(bit for bit in occupied if bit != bit_index)
                    elif heads[head_index] == "B" and bit_index not in occupied:
                        new_head = "A"
                        new_bits = tuple(sorted((*occupied, bit_index)))
                    else:
                        continue
                    new_heads = heads[:head_index] + new_head + heads[head_index+1:]
                    conversion = gauge(heads, occupied, left) * gauge(new_heads, new_bits, left)
                    converted[new_heads, new_bits][row, column] += injection * conversion * resolvent[row, 0]
    # Only R0 V R0 V R0 enters the g^2 coefficient. The common unsigned
    # R0 for each fixed species/data block makes one rational inverse sufficient.
    h2 = fmpq_mat(len(payloads), len(payloads))
    for block in converted.values():
        h2 -= block.transpose() * resolvent * block
    assert h2 == h2.transpose() and all(h2[0, i] == 0 for i in range(1, len(payloads)))
    onebody = fmpq_mat([[h2[i+1, j+1] - (h2[0, 0] if i == j else 0)
                        for j in range(3*n)] for i in range(3*n)])
    return onebody


def determinant(onebody, energy):
    """det(H(k)-energy), as a polynomial in x=2 cos k for the range-two symbol."""
    n = 2
    entries = [[defaultdict(fmpq) for _ in range(n)] for _ in range(n)]
    for i in range(3*n):
        for j in range(3*n):
            entries[i % n][j % n][i//n - j//n] += onebody[i, j]
    for i in range(n):
        entries[i][i][0] -= energy
    coefficients = defaultdict(fmpq)
    for sign, j in ((1, 0), (-1, 1)):
        for p, a in entries[0][j].items():
            for q, b in entries[1][1-j].items():
                coefficients[p+q] += sign*a*b
    assert all(coefficients[i] == coefficients[-i] for i in range(1, 5))
    x = fmpq_poly([0, 1])
    chebyshev = [fmpq_poly([2]), x]
    for _ in range(2, 5):
        chebyshev.append(x*chebyshev[-1] - chebyshev[-2])
    return fmpq_poly([coefficients[0]]) + sum(
        coefficients[i]*chebyshev[i] for i in range(1, 5)
    )


def negative_on_interval(poly):
    if poly(-2) >= 0 or poly(2) >= 0:
        return False
    chain = [poly, poly.derivative()]
    while not chain[-1].is_zero():
        chain.append(-(chain[-2] % chain[-1]))

    def variations(x):
        values = [p(x) for p in chain if p(x)]
        return sum((a > 0) != (b > 0) for a, b in zip(values, values[1:]))

    return variations(-2) == variations(2)


def gap_bounds(onebody):
    assert negative_on_interval(determinant(onebody, 0))
    # Negative determinants at both energies put one eigenvalue below -energy
    # and the other above +energy throughout the Brillouin zone.
    unit = fmpq(1, 10**16)
    lo, hi = 0, 10**9

    def excludes(p):
        return all(negative_on_interval(determinant(onebody, sign*p*unit)) for sign in (-1, 1))

    assert not excludes(hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if excludes(mid):
            lo = mid
        else:
            hi = mid
    return lo, hi


if __name__ == "__main__":
    states, walk = geometry_walk(2)
    resolvent = walk.inv()
    print("typed two-head geometries", len(states))
    print("bounds on the minimum absolute band energy in units of 1e-16")
    for label, gauge in (("published walk", parity), ("sign removed", lambda *_: 1)):
        print(label, *gap_bounds(direct_coefficient(states, resolvent, gauge)))
