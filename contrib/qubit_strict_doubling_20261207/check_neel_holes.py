"""Check the checkerboard hole expansion directly in physical occupation bases."""

from itertools import combinations
from math import comb, sqrt
from time import perf_counter

import numpy as np
from scipy.linalg import eigvalsh
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


def rotate(state, shift, length):
    mask = (1 << length) - 1
    return ((state << shift) & mask) | (state >> (length - shift))


def hop(state, site, step, length):
    target = (site + step) % length
    if state & (1 << target):
        return None
    dest = state ^ (1 << site) ^ (1 << target)
    return None if dest & rotate(dest, 1, length) else dest


def constrained_matrix(states, length, w=0):
    """Number-conserving leading model at a=1, mu=-1 on a closed basis."""
    index = {state: i for i, state in enumerate(states)}
    rows, cols, data = [], [], []
    moves = [(-2, -0.5), (2, -0.5)]
    if w:
        moves.extend([(-1, np.conj(w)), (1, w)])
    for col, state in enumerate(states):
        count2 = (state & rotate(state, 2, length)).bit_count()
        count3 = (state & rotate(state, 3, length)).bit_count()
        rows.append(col)
        cols.append(col)
        data.append(state.bit_count() - count2 - count3 / 3)
        for site in range(length):
            if state & (1 << site):
                for step, value in moves:
                    dest = hop(state, site, step, length)
                    if dest is not None:
                        rows.append(index[dest])
                        cols.append(col)
                        data.append(value)
    size = len(states)
    return coo_matrix((data, (rows, cols)), shape=(size, size)).tocsr()


def one_hop_source(cell_count, holes, w):
    """Construct W(w) applied to the even-sublattice Dicke state."""
    length = 2 * cell_count
    even = range(0, length, 2)
    checkerboard = sum(1 << j for j in even)
    normalization = sqrt(comb(cell_count, holes))
    source = {}
    for missing in combinations(even, holes):
        state = checkerboard ^ sum(1 << j for j in missing)
        for site in even:
            if state & (1 << site):
                for step, value in [(-1, np.conj(w)), (1, w)]:
                    dest = hop(state, site, step, length)
                    if dest is not None:
                        source[dest] = source.get(dest, 0) + value / normalization
    return source


def physical_coefficient(cell_count, holes):
    # A complex w with Re(w)=1 also checks interference of the two parents.
    source = one_hop_source(cell_count, holes, 1 + 0.37j)
    states = list(source)
    vector = np.array(list(source.values()))
    np.testing.assert_allclose(vector, 2 / sqrt(comb(cell_count, holes)))
    assert len(states) == (cell_count if holes == 1 else cell_count * (cell_count - 2))
    matrix = constrained_matrix(states, 2 * cell_count)
    solution = spsolve(matrix, vector)
    np.testing.assert_allclose(matrix @ solution, vector, atol=1e-13)
    return -float(np.vdot(vector, solution).real)


def relative_formula(cell_count):
    length = cell_count - 2
    q = 2 * np.pi * np.arange(length) / length
    green_plus = np.mean((1 + np.cos(q)) / (7 / 3 - np.cos(q)))
    cost, defect = 4 / 3, 2 / 3
    excess = 2 * defect / (cost**2 * (1 - defect * green_plus))
    return -8 * (length / cost + excess) / (cell_count - 1)


def check_small_full_ring():
    """Diagonalize the full fixed-N block without a sublattice restriction."""
    length, w = 12, 0.001
    for holes in (1, 2):
        occupied = length // 2 - holes
        states = []
        for sites in combinations(range(length), occupied):
            state = sum(1 << j for j in sites)
            if not state & rotate(state, 1, length):
                states.append(state)
        eigenvalues = eigvalsh(constrained_matrix(states, length, w).toarray(),
                               subset_by_index=[0, 1])
        predicted = physical_coefficient(length // 2, holes)
        np.testing.assert_allclose(eigenvalues / w**2, predicted, atol=0.0002, rtol=0)


def check_conditional_leg():
    """Compare literal spin flips to the sum of positive bond projectors."""
    length, t, g = 6, 0.5, 0.19
    delta = g**2 / t
    dimension = 1 << length
    direct = np.zeros((dimension, dimension))
    parent = np.zeros_like(direct)
    phi = np.array([0, -sqrt(t), sqrt(t), g / sqrt(t)])
    for state in range(dimension):
        for j in range(length):
            k = (j + 1) % length
            left = (state >> ((j - 1) % length)) & 1
            here, right = (state >> j) & 1, (state >> k) & 1
            direct[state, state] += t * (here != right) + delta * here * right
            if here != right:
                direct[state ^ (1 << j) ^ (1 << k), state] -= t
            direct[state ^ (1 << j), state] += g * (left - right)
            rest = state & ~((1 << j) | (1 << k))
            for output in (1, 2, 3):
                dest = rest | ((output >> 1) << j) | ((output & 1) << k)
                parent[dest, state] += phi[output] * phi[2 * here + right]
    np.testing.assert_allclose(direct, parent, atol=1e-14)
    spectrum = eigvalsh(parent)
    assert spectrum[0] >= -1e-12 and np.count_nonzero(spectrum < 1e-12) == 2


def main():
    start = perf_counter()
    print("M    dE1         dE2           (M-1)(dE2-2dE1)")
    for cell_count in (6, 8, 10, 15, 24, 40):
        e1 = physical_coefficient(cell_count, 1)
        e2 = physical_coefficient(cell_count, 2)
        np.testing.assert_allclose(e1, -3, atol=1e-12)
        np.testing.assert_allclose(e2, relative_formula(cell_count), atol=1e-12)
        print(f"{cell_count:2}  {e1:10.6f}  {e2:12.9f}  {(cell_count-1)*(e2-2*e1):15.9f}")
    for holes in range(7):
        assert all(abs(v) < 1e-14 for v in one_hop_source(6, holes, 1j).values())
    check_small_full_ring()
    check_conditional_leg()
    print(f"Limit {-6 * sqrt(10)/5:.9f}; full-ring and conditional-leg checks passed.")
    print(f"Elapsed {perf_counter() - start:.3f} s.")


if __name__ == "__main__":
    main()
