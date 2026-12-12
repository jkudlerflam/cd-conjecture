"""Exact signs for the tile-to-fermion construction in section 7.

Each nonempty trace history of matrix units has spin trace 1. Enumerate
logical occupations and dummy assignments, including tiles of odd logical
parity. Test the parity sum after first contracting the dummy pairs inside
each connected component. Pure Python with integer signs.
"""
from collections import defaultdict


def inversion_sign(sequence):
    """Sign for sorting distinct exterior generators, psi before bar."""
    seen, parity = 0, 0
    for g in sequence:
        assert not (seen >> g) & 1
        parity ^= (seen >> g).bit_count() & 1
        seen |= 1 << g
    return 1 - 2 * parity


def run(M, rows, components):
    N = len(rows)
    rows = tuple(tuple(row) for row in rows)
    assert all(sorted(x for interval in row for x in interval) == list(range(M))
               for row in rows)
    tiles = [(r, interval) for r, row in enumerate(rows) for interval in row]
    assert sorted(k for group in components for k in group) == list(range(len(tiles)))
    # Link z carries the output of row r and input of row r+1.
    def link(r, x):
        return r % N * M + x

    incidence = []
    for r, interval in tiles:
        incidence.append(sum(1 << link(t, x) for t in (r - 1, r) for x in interval))

    def signature(state):
        return sum(((mask & state).bit_count() & 1) << i
                   for i, mask in enumerate(incidence))

    assignments = defaultdict(list)
    for rho in range(1 << (M * N)):
        assignments[signature(rho)].append(rho)
    coverage = set()
    histories = 0
    odd_tiles = 0
    for data in range(1 << (M * N)):
        sig = signature(data)
        for dummy in assignments[sig]:
            # Adjacent spatial intervals are in their own cyclic order.
            # The dummy mode follows the data mode at each site.
            spatial, temporal = 0, 0
            data_generators = []
            dummy_sign = 1
            for component in components:
                generators = []
                for k in component:
                    r, interval = tiles[k]
                    crosses = interval[0] > interval[-1]
                    for output in (1, 0):
                        t = r if output else r - 1
                        leg = []
                        for x in interval:
                            z = link(t, x)
                            for mode, state in enumerate((data, dummy)):
                                if not ((state >> z) & 1):
                                    continue
                                # Generator indices 0 and 1 mod 4 are logical.
                                leg.append(4 * z + 2 * mode + output)
                                spatial ^= int(crosses and x < interval[0])
                                temporal ^= int(t == -1)
                        generators.extend(leg if output else reversed(leg))
                # Contract only dummy variables at this stage. Reorder the
                # logical subsequence back to its original order afterwards.
                logical = [i for i in generators if i % 4 < 2]
                dummy_sign *= inversion_sign(generators) * inversion_sign(logical)
                assert len(logical) % 2 == 0
                data_generators.extend(logical)
            base = dummy_sign * inversion_sign(data_generators)
            raw = {}
            for spatial_sign in (1, -1):
                for temporal_sign in (1, -1):
                    raw[spatial_sign, temporal_sign] = (
                        base * spatial_sign ** spatial * temporal_sign ** temporal)
            projected_twice = 0
            for p in (1, -1):
                contribution = raw[-p, -1] + p * raw[-p, 1]
                assert contribution == (2 if p == 1 - 2 * temporal else 0)
                projected_twice += contribution
            assert projected_twice == 2
            histories += 1
            odd_tiles += int(sig != 0)
            coverage.add((spatial, temporal))
    # A fixed partition into two disjoint spatial components has no winding
    # around space. Every occupation on the continued part occurs twice.
    expected_space = (0,) if len(components) == 2 else (0, 1)
    assert coverage == {(s, t) for s in expected_space for t in (0, 1)}, coverage
    assert 0 < odd_tiles < histories
    print("cells, rows, components, histories, histories with odd tile",
          M, N, len(components), histories, odd_tiles)


if __name__ == "__main__":
    # Every vertical link is eligible. In the second test the two independent
    # components are deliberately contracted in the opposite spatial order.
    run(3, [((2, 0), (1,)), ((0, 1), (2,)), ((1, 2), (0,))],
        [(4, 1, 5, 3, 0, 2)])
    run(4, [((3, 0), (1, 2))] * 2, [(3, 1), (0, 2)])
    run(4, [((3, 0), (1, 2)), ((0, 1), (2, 3))], [(2, 0, 1, 3)])

