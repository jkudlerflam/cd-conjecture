"""Exact scalar length comparisons and the modified transfer at finite controls."""
from functools import lru_cache
from itertools import product

from flint import fmpq, fmpq_mat

from check_finite import carrier, pair_hamiltonian, transfer, unit_circle_count


def bounds(target, D, mass=4):
    lower = fmpq(2, 3 * (2*D + 2*mass + 4)**(2*(target-1)))
    upper = (2 + fmpq(4**target, D)) / D**(2*target)
    assert 2*lower > (5*target+5)*upper
    return upper


def check_junctions(target=4):
    mass, walk, D = 4, fmpq(1, 8), 4**(target+2)
    upper = bounds(target, D, mass)
    kappa = 5*upper

    @lru_cache(None)
    def tree(m):
        return carrier(m, D, mass, walk, termination=1)

    def pair_return(m, l):
        pair = pair_hamiltonian(tree(m), tree(l))
        tip_root = (2*m-1)*(2*l)
        source = fmpq_mat(pair.nrows(), 1)
        source[tip_root, 0] = 1
        return pair.solve(source)[tip_root, 0]

    reference = pair_return(target, target)
    wall_mu = 2*reference - kappa*(target+1)
    lengths = range(1, target+3)
    for m, l in product(lengths, repeat=2):
        excess = wall_mu - 2*pair_return(m, l) + kappa*(m+1)
        if m == target and l == target:
            assert excess == 0
        elif m == target:
            assert excess >= -2*upper
        else:
            assert excess >= 3*upper
    print(f"M={target}, D={D}: verified all {len(lengths)**2} finite junction comparisons")


if __name__ == "__main__":
    check_junctions()
    for n, expected in ((3, 6), (10, 12)):
        m = n + 2
        D = 4**(m+2)
        bounds(m, D)
        T = transfer(n, D, walk=fmpq(1, 8), termination=1)
        level = fmpq(1, D**(2*m) * 10**(7*n+6))
        count = unit_circle_count(T, level)
        print(f"n={n}, D={D}: selector inequality holds, {count} simple Fermi points")
        assert count == expected
