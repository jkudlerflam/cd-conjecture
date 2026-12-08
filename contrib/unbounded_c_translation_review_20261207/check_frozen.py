"""Check the seven parameter budgets and diagonalize small original frozen h9 rings."""

import json
import sys
from collections import defaultdict
from itertools import product
from math import cos, log2, pi, sqrt
from pathlib import Path

import numpy as np

SOURCE = Path(__file__).resolve().parents[1] / "markerless_d9_d10"
sys.path.insert(0, str(SOURCE))
import bond9


def clock_cost(length):
    return 2 * (1 - cos(pi / (length + 1)))


def midpoint(period):
    left, centre, right = map(clock_cost, (period - 1, period, period + 1))
    density = (right - left) / 2
    return period * density + 2 - centre, (left - 2 * centre + right) / 2


def check_budgets():
    for n in (9, 10, 11, 12, 14, 16, 20):
        folder = SOURCE / "certificate"
        budget = json.loads((folder / f"finite_budget_n{n}.json").read_text())
        band = json.loads((folder / f"full_loop_bands_n{n}.json").read_text())
        g, port = budget["g_power"], budget["lambda_power"]
        # alpha,beta <= 1 in the published physical field and closing link.
        assert g <= -163 and port <= -359
        assert band["D"] == 1000 and band["eta_power"] < 0 and band["field_power"] < 0
        b = n + 1
        nu, margin = midpoint(b)
        assert clock_cost(b) > 2.0**g + 2.0 ** (2 * port - 1)
        assert log2(margin / (5 * sqrt(2))) > port
        print(f"n={n:2}  midpoint={nu:.9f}  isolated margin={margin:.9f}")


def ring_labels(word):
    pairs = list(zip(word, word[1:] + word[:1]))
    boundaries = tuple(j for j, (x, y) in enumerate(pairs) if x >= 2 and y not in (2, 3))
    forbidden = tuple(j for j, (x, y) in enumerate(pairs) if x < 2 and y in (2, 3))
    charge = sum(bond9.CHARGE[bond9.LET[x]] for x in word)
    return boundaries, forbidden, charge, sum(x >= 4 for x in word)


def wrong_cells(boundaries, forbidden, length, period):
    count = 0
    for j, end in enumerate(boundaries):
        start = boundaries[j - 1]
        size = (end - start) % length or length
        headless = any(0 < (k - start) % length < size for k in forbidden)
        count += size != period or headless
    return count


def check_ring(period, length):
    nu, gamma = midpoint(period)
    port = gamma / (10 * sqrt(2))
    bond = bond9.full_bond(dict(nu=nu, lam=port, g=.07, f=.04, K=0, D=3,
                                Delta=2 + clock_cost(period), td=.29,
                                phiA=.13, psiA=.73, psiB=-.47))
    # Import the literal physical bond. Retain both orientations on a two-site ring.
    moves = [[(divmod(int(dst), 9), bond[dst, src]) for dst in np.flatnonzero(bond[:, src])]
             for src in range(81)]
    sectors = defaultdict(list)
    for word in product(range(9), repeat=length):
        sectors[ring_labels(word)].append(word)

    energies = {}
    for (boundaries, forbidden, _, _), words in sectors.items():
        index = {word: k for k, word in enumerate(words)}
        matrix = np.zeros((len(words), len(words)), dtype=complex)
        for col, word in enumerate(words):
            for j, x in enumerate(word):
                k = (j + 1) % length
                for (left, right), amp in moves[9 * x + word[k]]:
                    target = list(word)
                    target[j], target[k] = left, right
                    matrix[index[tuple(target)], col] += amp
        assert np.allclose(matrix, matrix.conj().T, atol=1e-13, rtol=0)
        energy = np.linalg.eigvalsh(matrix)[0]
        mask = boundaries, forbidden
        energies[mask] = min(energy, energies.get(mask, np.inf))

    bottom = min(energies.values())
    minima = 0
    for (boundaries, forbidden), energy in energies.items():
        if not boundaries:
            assert energy >= -1e-12 and bottom < 0
            continue
        defects = wrong_cells(boundaries, forbidden, length, period)
        if defects:
            assert energy - bottom >= defects * (gamma - 5 * sqrt(2) * port) - 1e-12
        else:
            assert abs(energy - bottom) < 1e-12
            minima += 1
    assert minima == period
    print(f"L={length}  physical words={9**length}  period={period}  minimizing masks={minima}")


if __name__ == "__main__":
    check_budgets()
    for period, length in ((2, 2), (2, 4), (3, 3)):
        check_ring(period, length)
