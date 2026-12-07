"""Check the physical range-nine qubit chain and its wall sectors (J = 1).

Run with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python check.py.
The local vectors |A> in the Hamiltonian are unnormalized.
"""

from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import prod

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


TOL = 1e-9


def cell(spacing, color):
    return "0" + "1" * color + "0" * (spacing - 1 - color)


def unrotate(word, start):
    """Put the first letter of word at physical site start."""
    return word[-start:] + word[:-start] if start else word


def physical_matrix(length):
    """Assemble the rank-one word projectors in the physical computational basis."""
    windows = {}
    for spacing in (3, 4):
        words = [cell(spacing, u) for u in range(1, spacing)]
        swaps = {}
        for left, right in combinations(words, 2):
            a, b = left + right + "01", right + left + "01"
            swaps[a], swaps[b] = b, a
        windows[2 * spacing + 2] = swaps
    assert length >= max(windows)

    dimension = 2**length
    rows, cols, values = [], [], []
    markers = np.zeros(dimension, dtype=int)
    for x in range(dimension):
        word = f"{x:0{length}b}"
        doubled = word + word
        for j in range(length):
            markers[x] += doubled[j : j + 2] == "01"
            for size, swaps in windows.items():
                partner = swaps.get(doubled[j : j + size])
                if partner is None:
                    continue
                rotated = partner + doubled[j + size : j + length]
                y = int(unrotate(rotated, j), 2)
                rows.extend((x, y))
                cols.extend((x, x))
                values.extend((-1, 1))
    matrix = coo_matrix((values, (rows, cols)), shape=(dimension, dimension))
    return matrix.tocsr(), markers


def decode(word):
    length = len(word)
    doubled = word + word
    starts = [j for j in range(length) if doubled[j : j + 2] == "01"]
    gaps, colors = [], []
    for i, start in enumerate(starts):
        end = starts[(i + 1) % len(starts)]
        gap = (end - start) % length or length
        run = doubled[start + 1 : start + gap].split("0", 1)[0]
        assert 1 <= len(run) < gap
        gaps.append(gap)
        colors.append(len(run))
    return starts, gaps, colors


def encode(start, gaps, colors):
    word = "".join(cell(gap, u) for gap, u in zip(gaps, colors))
    return int(unrotate(word, start), 2)


def sector_matrix(length):
    """Decode each physical word, apply adjacent color swaps, and re-encode."""
    dimension = 2**length
    rows, cols, values = [], [], []
    markers = np.zeros(dimension, dtype=int)
    for x in range(dimension):
        starts, gaps, colors = decode(f"{x:0{length}b}")
        markers[x] = len(starts)
        if not starts:
            assert x in (0, dimension - 1)
            continue
        assert encode(starts[0], gaps, colors) == x
        for i, gap in enumerate(gaps):
            j = (i + 1) % len(gaps)
            if gap not in (3, 4) or gap != gaps[j] or colors[i] == colors[j]:
                continue
            partner = colors.copy()
            partner[i], partner[j] = partner[j], partner[i]
            y = encode(starts[0], gaps, partner)
            rows.extend((x, y))
            cols.extend((x, x))
            values.extend((-1, 1))
    return coo_matrix((values, (rows, cols)), shape=(dimension, dimension)).tocsr(), markers


def assert_zero(matrix):
    matrix.eliminate_zeros()
    assert matrix.nnz == 0


def physical_spectrum(matrix, markers, length):
    """Diagonalize all connected components of the raw physical matrix."""
    count, groups = connected_components(matrix, directed=False)
    buckets = [[] for _ in range(count)]
    for x, group in enumerate(groups):
        buckets[group].append(x)
    energies, wall_counts, labels = [], [], []
    for xs in buckets:
        assert np.all(markers[xs] == markers[xs[0]])
        energies.extend(np.linalg.eigvalsh(matrix[xs][:, xs].toarray()))
        wall_counts.extend([markers[xs[0]]] * len(xs))
        _, gaps, _ = decode(f"{xs[0]:0{length}b}")
        label = f"p={gaps[0]}" if gaps and len(set(gaps)) == 1 else "other"
        labels.extend([label] * len(xs))
    return np.array(energies), np.array(wall_counts), np.array(labels)


def rooted_compositions(total):
    if total == 0:
        yield ()
        return
    for first in range(2, total + 1):
        for tail in rooted_compositions(total - first):
            yield (first,) + tail


def rotations(gaps):
    return [gaps[i:] + gaps[:i] for i in range(len(gaps))]


@lru_cache(maxsize=None)
def exchange_minimum(spacing, cells, periodic):
    """Lowest eigenvalue and multiplicity of an independent sum of P-I."""
    q = spacing - 1
    dimension = q**cells
    states = np.arange(dimension)
    h = np.zeros((dimension, dimension))
    bonds = cells if periodic else cells - 1
    for i in range(bonds):
        j = (i + 1) % cells
        u, v = (states // q**i) % q, (states // q**j) % q
        swapped = states + (u - v) * (q**j - q**i)
        h[swapped, states] += 1
        h[states, states] -= 1
    levels = np.linalg.eigvalsh(h)
    return float(levels[0]), int(np.count_nonzero(levels < levels[0] + TOL))


def sector_minimum(gaps, active_spacings):
    if len(set(gaps)) == 1:
        p = gaps[0]
        if p in active_spacings:
            return exchange_minimum(p, len(gaps), True)
        return 0, (p - 1) ** len(gaps)

    # Cut an inactive boundary of the cycle, so every active run is open.
    cut = next(i for i, p in enumerate(gaps) if p != gaps[i - 1])
    line = gaps[cut:] + gaps[:cut]
    energy, multiplicity, first = 0, 1, 0
    for end in range(1, len(line) + 1):
        if end < len(line) and line[end] == line[first]:
            continue
        p, cells = line[first], end - first
        if p in active_spacings:
            e, m = exchange_minimum(p, cells, False)
        else:
            e, m = 0, (p - 1) ** cells
        energy, multiplicity = energy + e, multiplicity * m
        first = end
    return energy, multiplicity


def all_sectors(length, active_spacings=(3, 4)):
    """Count every wall pattern, including both words without a wall."""
    records = [((), 0, 2)]
    dimension = 2
    seen = set()
    for gaps in rooted_compositions(length):
        if gaps in seen:
            continue
        orbit = set(rotations(gaps))
        seen.update(orbit)
        translations, remainder = divmod(length * len(orbit), len(gaps))
        assert remainder == 0
        dimension += translations * prod(p - 1 for p in gaps)
        e, m = sector_minimum(gaps, active_spacings)
        records.append((gaps, e, translations * m))
    assert dimension == 2**length
    return records


def ground_info(records, field):
    levels = [(e + field * len(gaps), gaps, m) for gaps, e, m in records]
    lowest = min(e for e, _, _ in levels)
    wins = Counter()
    for e, gaps, m in levels:
        if e < lowest + TOL:
            key = f"p={gaps[0]}" if gaps and len(set(gaps)) == 1 else "other"
            wins[key] += m
    next_walls = min(e for e, _, _ in levels if e > lowest + TOL)
    return lowest, wins, next_walls - lowest


def main():
    length = 12
    matrix, markers = physical_matrix(length)
    reconstructed, marker_counts = sector_matrix(length)
    assert_zero(matrix - matrix.T)
    assert_zero(matrix - reconstructed)
    assert np.array_equal(markers, marker_counts)
    states = np.arange(2**length)
    permutation = ((states << 1) & (2**length - 1)) | (states >> (length - 1))
    assert_zero(matrix - matrix[permutation][:, permutation])
    assert np.array_equal(markers, markers[permutation])
    energies, wall_counts, labels = physical_spectrum(matrix, markers, length)
    print("L=12: all 4096 bitstrings; exact sector reconstruction and one-site translation.")
    for size, fields in ((12, (-1, 0, 1)), (24, (0, 1))):
        records = all_sectors(size)
        bare = [exchange_minimum(p, size // p, True)[0] for p in (3, 4)]
        print(f"L={size}: {len(records)} wall orbits including no walls; "
              f"unshifted uniform energies p=3 {bare[0]:.9f}, p=4 {bare[1]:.9f}.")
        for field in fields:
            e, multiplicities, sector_gap = ground_info(records, field)
            physical_gap = ""
            if size == length:
                levels = energies + field * wall_counts
                ground = levels < levels.min() + TOL
                assert abs(levels.min() - e) < TOL
                assert Counter(labels[ground]) == multiplicities
                physical_gap = f", full gap={levels[~ground].min() - e:.9f}"
            print(f"  lambda/J={field:+d} E0/J={e:.9f}, "
                  f"ground multiplicities={dict(multiplicities)}, "
                  f"next wall-orbit gap={sector_gap:.9f}{physical_gap}")

    # Four wall positions in the one-spacing family. The four-cell singlet
    # is fully antisymmetric and gains -2J on each of its four bonds.
    records = all_sectors(20, active_spacings=(5,))
    energy, multiplicities, sector_gap = ground_info(records, 0)
    assert abs(energy + 8) < TOL and multiplicities == {"p=5": 5}
    assert abs(sector_gap - 4) < TOL
    print(f"L=20 single spacing 5: {len(records)} wall orbits, E0/J={energy:.9f}, "
          f"five translated singlets, next wall-orbit gap={sector_gap:.9f}")


if __name__ == "__main__":
    main()
