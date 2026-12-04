"""Eight physical states. Each listed transition also has its adjoint."""
from itertools import product

import numpy as np


DATA = ("0", "1")
HEADS = ("A", "B", "XA", "XB")
BULK = DATA + HEADS
WALL = ("P", "Q")
LETTERS = BULK + WALL
CHARGE = dict(zip(LETTERS, (0, 2, -1, 1, -1, 1, 0, 1)))


def rules(w):
    """(input, output, coefficient, family), in physical left-to-right order."""
    result = []
    for s, b in product(HEADS, DATA):
        parity = -1 if s in ("A", "XA") and b == "1" else 1
        speed = 1 if s.startswith("X") else w
        result.append(((s, b), (b, s), -speed * parity, "base"))
    for s in ("A", "B"):
        result.append((("P", s), ("P", "X" + s), -1, "base"))
    result += [
        (("A", "1"), ("B", "0"), 1, "conversion"),
        (("0", "P"), ("XA", "Q"), 1, "wall"),
        (("XB", "P"), ("0", "Q"), -1, "wall"),
        (("P", "0"), ("Q", "A"), 1, "wall"),
        (("P", "B"), ("Q", "0"), 1, "wall"),
    ]
    return result


def full_bond(w, D, g, lam, U, field=0, a=4, termination=0, wall_mu=0):
    """The same Hermitian 64-by-64 bond is repeated at every physical site."""
    pairs = list(product(LETTERS, repeat=2))
    wall_energy = 2*lam + wall_mu*lam**2
    energies = {"0": 0, "1": field, "A": a, "B": a,
                "XA": a + D, "XB": a + D, "P": wall_energy, "Q": U + wall_energy}
    bond = np.diag([0.5 * (energies[x] + energies[y]) for x, y in pairs])
    for head in ("XA", "XB"):
        j = pairs.index(("P", head))
        bond[j, j] += termination
    weights = {"base": 1, "conversion": g, "wall": np.sqrt(lam * U)}
    for src, dst, amplitude, family in rules(w):
        i, j = pairs.index(dst), pairs.index(src)
        bond[i, j] += weights[family] * amplitude
        bond[j, i] += weights[family] * amplitude
    return bond


def wall_map():
    """Compute P->Q on the two flanking bulk sites directly from the bond."""
    pairs = list(product(BULK, repeat=2))
    C = np.zeros((len(pairs), len(pairs)), dtype=int)
    for src, dst, amplitude, family in rules(0):
        if family != "wall":
            continue
        for j, (left, right) in enumerate(pairs):
            if src == (left, "P"):
                C[pairs.index((dst[0], right)), j] += amplitude
            if src == ("P", right):
                C[pairs.index((left, dst[1])), j] += amplitude
    return pairs, C
