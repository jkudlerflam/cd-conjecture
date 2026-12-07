"""Independent finite checks for the physical few-wall bound and the patch trial."""

import argparse
from collections import defaultdict
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "d8_wall_band_20261204"))
from bond import BULK, CHARGE, DATA, LETTERS, WALL, full_bond, rules, wall_map


def flank_check():
    pairs, emission = wall_map()
    square = emission.T @ emission
    flank_diagonal = np.array(
        [int(x in ("0", "XB")) + int(y in ("0", "B")) for x, y in pairs]
    )
    cross = square - np.diag(flank_diagonal)
    vacuum = np.array([x in DATA and y in DATA for x, y in pairs])
    outgoing = cross[np.ix_(~vacuum, vacuum)]
    assert not np.any(cross[np.ix_(vacuum, vacuum)])
    gram = outgoing.T @ outgoing
    assert np.array_equal(gram, np.diag([2, 0, 0, 0]))
    norm = np.max(np.abs(np.linalg.eigvalsh(cross)))
    assert norm <= 2 + 1.e-12
    return {"cross_norm": round(float(norm), 12), "source_gram_diagonal": [2, 0, 0, 0]}


def geometry_check():
    count = 0
    for length in range(3, 13):
        for walls in product((False, True), repeat=length):
            missing = sum(
                walls[j] * (int(walls[j-1]) + int(walls[(j+1) % length]))
                for j in range(length)
            )
            adjacent = sum(x and y for x, y in zip(walls, walls[1:] + walls[:1]))
            assert missing == 2 * adjacent
            for j, is_wall in enumerate(walls):
                if not is_wall:
                    assert int(walls[j-1]) + int(walls[(j+1) % length]) <= 2
            count += 1
    return {"min_length": 3, "max_length": 12, "wall_position_patterns": count}


def rotation_check():
    """Integer coefficient check on two walls sharing both bulk flanks."""
    words = list(product(WALL, BULK, WALL, BULK))
    index = {word: i for i, word in enumerate(words)}
    shape = len(words), len(words)
    by_wall = {j: np.zeros(shape, dtype=int) for j in (0, 2)}
    by_side = {side: np.zeros(shape, dtype=int) for side in ("left", "right")}
    ports = [(src, dst, amplitude) for src, dst, amplitude, family in rules(0)
             if family == "wall"]
    for col, word in enumerate(words):
        for j in range(4):
            k = (j + 1) % 4
            for src, dst, amplitude in ports:
                if (word[j], word[k]) != src:
                    continue
                after = list(word)
                after[j], after[k] = dst
                row = index[tuple(after)]
                wall, side = (j, "right") if src[0] == "P" else (k, "left")
                by_wall[wall][row, col] += amplitude
                by_side[side][row, col] += amplitude

    emit = sum(by_wall.values())
    t = emit + emit.T
    n = np.diag([word.count("Q") for word in words])
    left, right = (by_side[k] - by_side[k].T for k in ("left", "right"))
    s = left + right
    assert np.array_equal(s @ n - n @ s, -t)
    # Four times the second derivative, using doubled layer weights to keep integers.
    doubled = (left, 2 * right, left)
    second4 = sum(a @ a for a in doubled)
    second4 += 2 * sum(a @ b for j, a in enumerate(doubled) for b in doubled[j+1:])
    assert np.array_equal(second4, 4 * (s @ s))
    commutator = emit @ emit.T - emit.T @ emit
    assert np.array_equal(s @ t - t @ s, 2 * commutator)
    mass_second = (second4 @ n + n @ second4) // 4 - 2 * (s @ n @ s)
    assert np.array_equal(mass_second + 2 * (s @ t - t @ s), 2 * commutator)
    interwall = commutator - sum(c @ c.T - c.T @ c for c in by_wall.values())
    all_p = np.array([word.count("Q") == 0 for word in words])
    assert not np.any(interwall[:, all_p]) and not np.any(interwall[all_p, :])
    assert np.array_equal(interwall @ n, n @ interwall)
    assert np.any(interwall)
    return {"walls": "1010", "dimension": len(words),
            "interwall_Q_exchange_nonzero_entries": int(np.count_nonzero(interwall)),
            "commutes_with_Q_count": True, "bilaterally_zero_on_all_P": True}


def ring_check(u, chi):
    a, w, detuning = 4, 0.5, 1
    lam, upper, g, nu = 1 / 32, 32, 0.25, 0
    tau = lam**2 * g**2
    c = 0.5
    bond = full_bond(w, detuning, g, lam, upper, field=u*tau, a=a,
                     termination=1, wall_mu=nu).astype(complex)
    pairs = list(product(LETTERS, repeat=2))
    i, j = pairs.index(("1", "0")), pairs.index(("0", "1"))
    bond[i, j] += 1j * chi * tau
    bond[j, i] -= 1j * chi * tau
    moves = {
        pair: [(pairs[row], bond[row, i]) for row in np.flatnonzero(bond[:, i])]
        for i, pair in enumerate(pairs)
    }
    across = set()
    for pair in product(BULK, repeat=2):
        for target, _ in moves[pair]:
            if target == pair:
                continue
            changes = tuple(CHARGE[y] - CHARGE[x] for x, y in zip(pair, target))
            assert changes[0] == -changes[1] and changes[0] != 0
            across.add(changes)

    results = {}
    for wall_word in ("0000", "1000", "1010", "1100", "1110", "1111"):
        length = len(wall_word)
        alphabets = [WALL if x == "1" else BULK for x in wall_word]
        charges = defaultdict(list)
        for word in product(*alphabets):
            charges[sum(CHARGE[x] for x in word)].append(word)
        sector_minima = []
        for words in charges.values():
            indices = {word: j for j, word in enumerate(words)}
            h = np.zeros((len(words), len(words)), dtype=complex)
            for col, word in enumerate(words):
                for j in range(length):
                    k = (j + 1) % length
                    for (x, y), amplitude in moves[word[j], word[k]]:
                        after = list(word)
                        after[j], after[k] = x, y
                        h[indices[tuple(after)], col] += amplitude
            assert np.array_equal(h, h.conj().T)
            sector_minima.append(float(np.linalg.eigvalsh(h)[0]))
        minimum = min(sector_minima)
        s = wall_word.count("1")
        adj = sum(x == y == "1" for x, y in zip(wall_word, wall_word[1:] + wall_word[:1]))
        lower = 2 * lam * adj + (nu - 8 / c) * lam**2 * s
        lower -= (max(-u, 0) + abs(chi)) * tau * length
        assert minimum >= lower - 1.e-11
        if s == 0 and chi == 0:
            assert abs(minimum - min(u, 0) * tau * length) <= 1.e-11
        results[wall_word] = {"bottom": round(minimum, 12), "bound": lower,
                              "charge_blocks": len(charges)}
    return {"a": a, "D": detuning, "w": w, "lambda": lam, "U": upper,
            "g": g, "u": u, "chi": chi, "nu": nu, "c": c,
            "bulk_cut_charge_transfers": sorted(map(list, across)), "sectors": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = {"flanks": flank_check(), "geometry": geometry_check(),
              "quadratic_wall_rotation": rotation_check(),
              "literal_four_site_real_rings": ring_check(u=-0.25, chi=0),
              "literal_four_site_chiral_rings": ring_check(u=0.25, chi=0.25)}
    result = json.dumps(report, indent=2) + "\n"
    if args.output:
        args.output.write_text(result)
    else:
        print(result, end="")


if __name__ == "__main__":
    main()
