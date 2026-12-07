"""Full 18-qubit check of the period-three/six Ising model, with J = 1."""

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.csgraph import connected_components

from check import assert_zero, cell


def bits(word):
    """The first character is physical site zero, the least significant bit."""
    return int(word[::-1], 2)


def physical_spectrum(length=18):
    assert length >= 14 and length % 6 == 0
    states = np.arange(2**length, dtype=np.int64)
    full = 2**length - 1
    markers = np.zeros_like(states)
    inert = np.zeros_like(states)
    count = np.zeros_like(states)
    diagonal = np.zeros_like(states)
    sources, targets = [], []
    for p, lanes in ((3, 1), (6, 2)):
        words = [cell(p, u + 1) for u in range(2**lanes)]
        z = np.zeros(2**(p + 2), dtype=int)
        flips = np.zeros((lanes, 2**(2*p + 2)), dtype=int)
        for u, left in enumerate(words):
            z[bits(left + "01")] = 2*u.bit_count() - lanes
            for v, right in enumerate(words):
                before = bits(left + right + "01")
                for a in range(lanes):
                    after = bits(words[u ^ (1 << a)] + words[v ^ (1 << a)] + "01")
                    flips[a, before] = before ^ after
        for j in range(length):
            view = ((states >> j) | (states << (length - j))) & full
            if p == 6:
                marker_here = (view & 3) == bits("01")
                inert_here = (view & 255) == bits(cell(6, 5) + "01")
                markers |= marker_here.astype(np.int64) << j
                inert |= inert_here.astype(np.int64) << j
                count += marker_here
            diagonal += z[view & (len(z) - 1)]
            for table in flips:
                delta = table[view & (len(table) - 1)]
                active = np.flatnonzero(delta)
                d = delta[active]
                sources.append(active)
                targets.append(active ^ (((d << j) | (d >> (length - j))) & full))
    x, y = np.concatenate(sources), np.concatenate(targets)
    assert np.array_equal(markers[x], markers[y]) and np.array_equal(inert[x], inert[y])
    exchange = coo_matrix((-np.ones(len(x)), (x, y)), shape=(len(states), len(states))).tocsr()
    hamiltonian = exchange + diags(diagonal, dtype=float, format="csr")
    translate = ((states << 1) & full) | (states >> (length - 1))
    assert_zero(hamiltonian - hamiltonian.T)
    assert_zero(hamiltonian - hamiltonian[translate][:, translate])
    assert np.array_equal(count, count[translate])

    # Only connected components of the literal off-diagonal matrix enter the
    # diagonalization. Batch equal-sized blocks; every physical eigenvalue is kept.
    _, labels = connected_components(exchange, directed=False)
    sizes = np.bincount(labels)
    starts = np.cumsum(sizes) - sizes
    order = np.argsort(labels, kind="stable")
    energy = diagonal.astype(float)
    for size in np.unique(sizes[sizes > 1]):
        offsets = starts[sizes == size]
        members = order[offsets[:, None] + np.arange(size)]
        rr, cc = np.broadcast_arrays(members[:, :, None], members[:, None, :])
        blocks = np.asarray(hamiltonian[rr.ravel(), cc.ravel()]).reshape(-1, size, size)
        energy[members] = np.linalg.eigvalsh(blocks)
    return energy, count, markers, inert


def main():
    length = 18
    bare, count, markers, inert = physical_spectrum(length)
    registry_masks = {}
    for field, p, lanes in ((-1, 3, 1), (0, 6, 2), (1, 6, 2)):
        cells = length // p
        expected = field*cells - 2*lanes / np.sin(np.pi / (2*cells))
        pattern = sum(1 << j for j in range(0, length, p))
        offsets = [pattern << r for r in range(p)]
        registry_masks[p] = offsets
        correct_registry = np.isin(markers, offsets) & (inert == 0)
        levels = bare + field*count
        lowest = levels.min()
        ground = levels < lowest + 1e-9
        assert abs(lowest - expected) < 1e-9
        assert sorted(markers[ground].tolist()) == sorted(offsets)
        assert np.all(correct_registry[ground])
        print(f"L={length} lambda={field:+d} E0={lowest:.12f} period={p} vacua={ground.sum()} "
              f"gap={levels[~ground].min()-lowest:.9f} "
              f"gap_to_other_registries_or_inert={levels[~correct_registry].min()-lowest:.9f} "
              f"gap_to_inert={levels[inert != 0].min()-lowest:.9f}")
    n3, n6 = length // 3, length // 6
    crossing = (2/np.sin(np.pi/(2*n3)) - 4/np.sin(np.pi/(2*n6))) / (n3-n6)
    levels = bare + crossing*count
    ground = levels < levels.min() + 1e-9
    assert np.all(inert[ground] == 0)
    assert sorted(markers[ground].tolist()) == sorted(registry_masks[3] + registry_masks[6])
    print(f"L={length} finite crossing lambda={crossing:.12f} E0={levels.min():.12f} "
          f"vacua={ground.sum()} gap={levels[~ground].min()-levels.min():.9f}")


if __name__ == "__main__":
    main()
