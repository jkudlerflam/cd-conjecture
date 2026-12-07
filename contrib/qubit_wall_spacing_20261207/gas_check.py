"""Physical-qubit checks of the hard-rod / two-XX-chain switch, in units J=1."""
from collections import Counter
from itertools import combinations, product
from math import cos, pi, prod, sin, tan
from random import Random


def physical_row(word, length):
    """Construct one row from the literal projectors, including repeated ring bonds."""
    n = [(word >> j) & 1 for j in range(length)] * 3
    marker = tuple(j for j in range(length) if n[j] and n[j+1])
    cell = tuple(j for j in marker if (j+7) % length in marker
                 and not any(n[j+k] for k in (2, 4, 6)))
    allowed = [not any((j-k) % length in marker for k in range(8)) for j in range(length)]
    steps = []
    for j in range(length):
        if (allowed[j] and allowed[(j+1) % length] and not n[(j-1) % length] and not n[j+2]
                and n[j] != n[j+1]):
            steps.append((j, (j+1) % length))
    for j in cell:
        if (j+7) % length in cell:
            for a in (3, 5):
                if n[j+a] != n[j+7+a]:
                    steps.append(((j+a) % length, (j+7+a) % length))
    return marker, cell, Counter(word ^ (1 << i) ^ (1 << j) for i, j in steps)


def ground_radius(component, rows):
    """Bracket the Perron root of a connected nonnegative adjacency matrix."""
    if len(component) == 1:
        return 0.0
    index = {s:i for i, s in enumerate(component)}
    neighbors = [[index[t] for t, count in rows[s][2].items() for _ in range(count)] for s in component]
    v = [1.] * len(component)
    for _ in range(6000):
        av = [sum(v[j] for j in hops) for hops in neighbors]
        ratios = [a/b for a, b in zip(av, v)]
        if max(ratios) - min(ratios) < 1e-9:
            return (max(ratios) + min(ratios)) / 2
        updated = [a+b for a, b in zip(av, v)]
        norm = max(updated)
        v = [x/norm for x in updated]
    raise ArithmeticError("Perron bounds did not converge")


def rods_energy(length, count):
    return -2 * sin(pi * count / (length-count)) / sin(pi / (length-count))


def full_fourteen():
    length = 14
    rows = [physical_row(s, length) for s in range(1 << length)]
    seen = set()
    levels = []
    for s, (markers, cells, moves) in enumerate(rows):
        for t, multiplicity in moves.items():
            assert rows[t][:2] == (markers, cells) and rows[t][2][s] == multiplicity
        if s in seen:
            continue
        component = [s]
        seen.add(s)
        for u in component:
            for t in rows[u][2]:
                if t not in seen:
                    seen.add(t)
                    component.append(t)
        levels.append((-ground_radius(component, rows), len(cells), markers))
    for field, expected_cells in ((0, 0), (-3, 2)):
        energies = [(bare+field*c, c, m) for bare, c, m in levels]
        low = min(e for e, _, _ in energies)
        ground = [(c, m) for e, c, m in energies if abs(e-low) < 1e-7]
        assert all(c == expected_cells for c, _ in ground)
        expected = min(rods_energy(length, k) for k in range(8)) if field == 0 else 2 * field - 4
        assert abs(low - expected) < 1e-8
        assert len(ground) == (1 if field == 0 else 7)
        if field == 0:
            assert ground[0][1] == ()
        other = min(e for e, c, m in energies if (bool(m) if field == 0 else c != 2))
        print(f"L=14 field={field} E0={low:.10f} ground multiplicity={len(ground)} "
              f"gap to other gas/cell sectors={other-low:.8f}")


def rods_wave(word, length):
    sites = [j for j in range(length) if (word >> j) & 1]
    squeezed = [site-rank for rank, site in enumerate(sites)]
    return prod(sin(pi*(y-x)/(length-len(sites))) for x, y in combinations(squeezed, 2))


def sampled_twenty_one():
    length = 21
    random = Random(1207)
    for _ in range(5000):
        s = random.randrange(1 << length)
        markers, cells, moves = physical_row(s, length)
        for t, multiplicity in moves.items():
            m2, c2, reverse = physical_row(t, length)
            assert (m2, c2) == (markers, cells) and reverse[s] == multiplicity
    count = min(range(11), key=lambda k: rods_energy(length, k))
    target = rods_energy(length, count)
    samples = 0
    while samples < 100:
        sites = random.sample(range(length), count)
        s = sum(1 << j for j in sites)
        markers, cells, moves = physical_row(s, length)
        if markers:
            continue
        assert not cells
        row_energy = -sum(w*rods_wave(t, length) for t, w in moves.items())/rods_wave(s, length)
        assert abs(row_energy - target) < 1e-10
        samples += 1
    # Three sites per XX lane. On each partially filled triangle the equal-
    # amplitude state has adjacency eigenvalue two. Each lane can have N=1 or 2.
    checked = 0
    for offset in range(7):
        for bits in product((0, 1), repeat=6):
            if sum(bits[::2]) not in (1, 2) or sum(bits[1::2]) not in (1, 2):
                continue
            places = [7*i+a for i in range(3) for a in (0, 1)]
            places += [7*i+a for i in range(3) for a, b in zip((3, 5), bits[2*i:2*i+2]) if b]
            s = sum(1 << ((j+offset) % length) for j in places)
            marks, cells, moves = physical_row(s, length)
            assert len(marks) == len(cells) == 3 and sum(moves.values()) == 4
            checked += 1
    print(f"L=21 gas N={count} E={target:.10f}, checked {samples} positive rod wavefunction rows; "
          f"{checked} two-XX rows with E=-13 at field=-3")


if __name__ == "__main__":
    full_fourteen()
    sampled_twenty_one()
    lo, hi = 0., pi/2
    for _ in range(60):
        x = (lo + hi)/2
        if tan(x) < pi+x:
            lo = x
        else:
            hi = x
    print(f"rho={x/(pi+x):.12f} e_g/J={-2*cos(x):.12f} lambda_cross/J={-14*cos(x)+4/pi:.12f}")
