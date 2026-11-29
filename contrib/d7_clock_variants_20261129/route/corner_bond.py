"""One-site invariant seven-letter bond with a cross-boundary data exchange."""

from itertools import product
from math import sqrt
import json


LETTERS = ("L0", "L1", "R0", "R1", "W", "A", "B")
HEADS = ("W", "A", "B")
CHARGE = dict(zip(LETTERS, (0, 2, 0, 2, 0, -1, 1)))


def transitions(g, lam, weak_rl):
    """One direction of each Hermitian support, as (output, input, weight)."""
    moves = [(("L" + str(bit), head), (head, "R" + str(bit)),
              -((-1)**bit if head == "A" else 1))
             for bit in (0, 1) for head in HEADS]
    moves.extend([
        (("B", "A"), ("W", "W"), lam),
        (("A", "B"), ("W", "W"), -lam),
        (("B", "R0"), ("A", "R1"), g),
        (("R1", "L0"), ("R0", "L1"), weak_rl),
    ])
    return moves


def full_bond(*, g, lam, nu, delta=2-sqrt(2), penalty=0,
              mu=1/256, kappa=(8+1j)/256):
    """Complete 49 by 49 bond for the two-bit schedule; requires NumPy."""
    import numpy as np

    tau = lam**2 * g**2 / 16
    index = {letters: i for i, letters in enumerate(product(LETTERS, repeat=2))}
    matrix = np.zeros((49, 49), dtype=complex)
    for out, inp, value in transitions(g, lam, tau*kappa):
        row, col = index[out], index[inp]
        matrix[row, col] += value
        matrix[col, row] += value.conjugate()
    onsite = {s: nu*(s in HEADS) + delta*(s in ("A", "B")) + tau*mu*CHARGE[s]/2 for s in LETTERS}
    for (a, b), i in index.items():
        matrix[i, i] += (onsite[a] + onsite[b]) / 2
        matrix[i, i] += penalty * (a.startswith("L") and b.startswith("R"))
    return matrix


def boundary_and_defect(word):
    boundary = [not a.startswith("L") and not b.startswith("R") for a, b in zip(word, word[1:])]
    defect = sum(a.startswith("L") and b.startswith("R") for a, b in zip(word, word[1:]))
    return boundary, defect


def invariants():
    moves = transitions(1, 1, 1+1j)
    directed = [(out, inp) for out, inp, _ in moves] + [(inp, out) for out, inp, _ in moves]
    assert len(set(directed)) == len(directed)
    for output, inp in directed:
        assert sum(CHARGE[s] for s in inp) == sum(CHARGE[s] for s in output)
        assert sum(s in HEADS for s in inp) == sum(s in HEADS for s in output)
        for left, right in product(LETTERS, repeat=2):
            before = (left,) + inp + (right,)
            after = (left,) + output + (right,)
            assert boundary_and_defect(before) == boundary_and_defect(after)
    return dict(physical_d=len(LETTERS), hermitian_transition_supports=len(moves),
                directed_matrix_units=len(directed), four_site_contexts=len(directed)*49)


if __name__ == "__main__":
    print(json.dumps(invariants(), indent=2))
