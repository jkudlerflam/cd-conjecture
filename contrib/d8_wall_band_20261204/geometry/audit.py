"""Exact fixed-wall Schur and two-cell Fock checks with python-flint.

The word calculation enumerates physical letters, their signed moves and their
genuine conversion coordinates. It uses no parity gauge during the solves.
"""
import argparse
from functools import cache
from itertools import product
import json
from pathlib import Path
import sys

from flint import fmpq as Q, fmpq_mat as Mat

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check_finite import transfer


DATA = ("0", "1")
HEADS = ("A", "B", "XA", "XB")
BULK = DATA + HEADS
WALK = Q(1, 2)


def site_energy(s):
    return 0 if s in DATA else 4 + int(s.startswith("X"))


def wall_check():
    flanks = list(product(BULK, repeat=2))
    excite = Mat(36, 36)
    for i, (left, right) in enumerate(flanks):
        if left == "0":
            excite[flanks.index(("XA", right)), i] += 1
        if left == "XB":
            excite[flanks.index(("0", right)), i] -= 1
        if right == "0":
            excite[flanks.index((left, "A")), i] += 1
        if right == "B":
            excite[flanks.index((left, "0")), i] += 1
    virtual = -excite.transpose() * excite
    vacuum = {}
    for ends in product(DATA, repeat=2):
        i = flanks.index(ends)
        expected = {ends: -(ends.count("0"))}
        if ends == ("0", "0"):
            expected.update({("XA", "B"): -1, ("XB", "A"): 1})
        assert all(virtual[j, i] == expected.get(pair, 0) for j, pair in enumerate(flanks))
        vacuum["".join(ends)] = int(virtual[i, i])

    t = Q(1, 4)
    lam, U = t**5, t**-30
    inv = Mat(36, 36)
    for i, (x, y) in enumerate(flanks):
        # Isolated three-site gadget, spectral parameter zero, no data field.
        # A central Q disables the P-dependent switch.
        inv[i, i] = 1 / (U + 2*lam + site_energy(x) + site_energy(y))
    err = -lam*U * excite.transpose() * inv * excite - lam*virtual
    upper = max(sum(abs(err[i, j]) for j in range(36)) for i in range(36))
    assert 0 < upper < (lam**2 * t**2) / 10**10
    return {"vacuum_diagonal_in_lambda_units": vacuum, "t": str(t),
            "finite_U_three_site_schur_norm_upper": str(upper),
            "upper_in_target_t12_units": str(upper / t**12)}


def descriptor(word):
    i = next(j for j, x in enumerate(word) if x in HEADS)
    letter = word[i]
    return (word[:i] + word[i+1:], letter[-1]), i + len(word)*int(letter.startswith("X"))


@cache
def words(cell):
    tape, species = cell
    return tuple(tape[:j] + (letter,) + tape[j:]
                 for letter in (species, "X"+species) for j in range(len(tape)+1))


@cache
def cell_matrix(cell):
    material = words(cell)
    h = Mat(len(material), len(material))
    for i, word in enumerate(material):
        j = next(k for k, s in enumerate(word) if s in HEADS)
        carrier = word[j]
        h[i, i] = site_energy(carrier)
        # Physical P is exactly to the left of the leftmost word position.
        if j == 0:
            target = carrier[-1] if carrier.startswith("X") else "X"+carrier
            h[material.index((target,)+word[1:]), i] -= 1
        for k in (j-1, j+1):
            if 0 <= k < len(word):
                bit = word[k]
                speed = Q(1) if carrier.startswith("X") else WALK
                amplitude = speed if carrier[-1] == "A" and bit == "1" else -speed
                moved = list(word)
                moved[k], moved[j] = moved[j], moved[k]
                h[material.index(tuple(moved)), i] += amplitude
    return h


def pair_matrix(pair):
    left, right = (cell_matrix(cell) for cell in pair)
    n = left.nrows()
    operator = Mat(n*n, n*n)
    for i, j, k in product(range(n), repeat=3):
        operator[i*n+j, k*n+j] += left[i, k]
        operator[i*n+j, i*n+k] += right[j, k]
    return operator


def flip(word):
    for i in range(len(word)-1):
        local = word[i:i+2]
        if local in (("A", "1"), ("B", "0")):
            after = ("B", "0") if local == ("A", "1") else ("A", "1")
            return descriptor(word[:i] + after + word[i+2:])
    return None


def flip_blocks(amplitudes, rail, columns):
    out = {}
    for pair, array in amplitudes.items():
        for i, j in product(range(rail), repeat=2):
            old = (i, j)
            for side in (0, 1):
                transition = flip(words(pair[side])[old[side]])
                if transition is None:
                    continue
                cell, pos = transition
                new_pair = (cell, pair[1]) if side == 0 else (pair[0], cell)
                dst = pos*rail+j if side == 0 else i*rail+pos
                if new_pair not in out:
                    out[new_pair] = Mat(rail**2, columns)
                target = out[new_pair]
                for col in range(columns):
                    target[dst, col] += array[i*rail+j, col]
    return out


def contract(left, right, columns):
    answer = Mat(columns, columns)
    for key in left.keys() & right.keys():
        answer += left[key].transpose() * right[key]
    return answer


def fock_check(n):
    bits = list(product(DATA, repeat=2*n))
    columns = len(bits)
    rail = 2*(n+2)
    src = {}
    for col, tape in enumerate(bits):
        for lh, rh, sign in (("XA","B",-1), ("XB","A",1)):
            left, j = descriptor(("0",) + tape[:n] + (lh,))
            right, k = descriptor((rh,) + tape[n:] + ("0",))
            key = left, right
            if key not in src:
                src[key] = Mat(rail**2, columns)
            src[key][j*rail+k, col] = sign
    initial = {key: pair_matrix(key).solve(array) for key, array in src.items()}
    changed = flip_blocks(initial, rail, columns)
    between = {key: pair_matrix(key).solve(array) for key, array in changed.items()}
    h0 = -contract(src, initial, columns)
    h1 = contract(initial, changed, columns)
    h2 = -contract(changed, between, columns)
    tblock = transfer(n, D=1, mass=4, walk=WALK)
    prediction = Mat(columns, columns)
    for col, tape in enumerate(bits):
        prediction[col, col] = h2[0, 0]
        for i, j in product(range(n), repeat=2):
            k = n+j
            if tape[i] == tape[k]:
                continue
            swapped = list(tape)
            swapped[i], swapped[k] = swapped[k], swapped[i]
            prediction[bits.index(tuple(swapped)), col] += (-1)**tape[i+1:k].count("1") * tblock[i, j]
    assert all(h0[i,j] == (h0[0,0] if i == j else 0) for i,j in product(range(columns), repeat=2))
    assert h1 == Mat(columns, columns)
    assert h2 == prediction
    return {"n": n, "occupations_checked": list(range(2*n+1)), "Fock_dimension": columns,
            "entries_checked_at_each_conversion_order": columns**2,
            "literal_pair_block_dimension": rail**2, "order_g0_scalar": str(h0[0,0]),
            "order_g1_zero": True, "order_g2_scalar": str(h2[0,0]),
            "transfer": [[str(tblock[i,j]) for j in range(n)] for i in range(n)],
            "all_Fock_entries_exactly_equal_to_scalar_plus_shifted_hopping": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = {"arithmetic": "exact rational", "carrier_mass": 4, "express_detuning": 1,
              "data_walk": str(WALK), "single_wall": wall_check(),
              "two_cells": [fock_check(n) for n in (1, 2)]}
    encoded = json.dumps(report, indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
