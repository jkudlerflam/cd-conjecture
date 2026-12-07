"""Follow the uniform qubit interpolation from the critical antiferromagnetic Ising chain."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh

from codex.work_C143.ed import bond, ham_sparse, momentum_projector


HERE = Path(__file__).resolve().parent
FIELD = 1.755


def sample(length, s):
    exchange = [[0, 9*s/16, 0], [7*s/16, 0, 0], [0, 0, 1]]
    local_bond = bond(exchange, B=(s - 1, 0, -FIELD*s))
    hamiltonian = ham_sparse(local_bond, length)
    levels = []
    ground_energy = np.inf
    max_residual = 0.0
    total_dimension = 0
    for momentum in range(length):
        projector = momentum_projector(length, momentum)
        block = projector.conj().T @ hamiltonian @ projector
        total_dimension += block.shape[0]
        if block.shape[0] <= 192:
            e, v = eigh(block.toarray(), subset_by_index=(0, 2))
        else:
            rng = np.random.default_rng(120701 + 100*length + momentum)
            start = rng.normal(size=block.shape[0]) + 1j*rng.normal(size=block.shape[0])
            e, v = eigsh(block, k=3, which="SA", tol=1e-12, v0=start)
            order = np.argsort(e)
            e, v = e[order], v[:, order]
        max_residual = max(max_residual, float(np.max(np.linalg.norm(block @ v - v*e, axis=0))))
        levels.extend((float(value), momentum) for value in e)
        if e[0] < ground_energy:
            ground_energy = e[0]
            ground = projector @ v[:, 0]

    assert total_dimension == 2**length and max_residual < 1e-8
    levels.sort()
    gap1, gap2 = (levels[i][0] - ground_energy for i in (1, 2))
    words = np.arange(2**length)
    neel = sum((-1)**j * (1 - 2*((words >> j) & 1)) for j in range(length)) / length
    neel_squared = np.vdot(ground, neel**2 * ground).real
    chiral_image = np.zeros_like(ground, dtype=complex)
    for j in range(length):
        a = length - 1 - j
        b = length - 1 - ((j + 2) % length)
        # XY-YX sends a word to the two flipped spins with amplitude i*(z_b-z_a).
        amplitude = 2j * (((words >> a) & 1) - ((words >> b) & 1))
        chiral_image[words ^ (1 << a) ^ (1 << b)] += (-1)**j * amplitude * ground / length
    chirality_squared = np.vdot(chiral_image, chiral_image).real
    if s == 0:
        assert abs(ground_energy + 2/np.sin(np.pi/(2*length))) < 1e-10
        assert abs(gap1 - 2*np.tan(np.pi/(4*length))) < 1e-10
    return dict(L=length, s=s, E0=float(ground_energy), gap1=float(gap1), gap2=float(gap2),
                momenta=[m for _, m in levels[:3]], neel_squared=float(neel_squared),
                chirality_squared=float(chirality_squared), max_residual=max_residual)


if __name__ == "__main__":
    path = (0, 0.25, 0.5, 0.75, 0.9, 0.95, 0.98, 0.99, 1)
    rows = [sample(length, s) for length in (8, 12, 16) for s in path]
    reference_file = HERE.parent / "qubit_chirality_field_diagram_20261118/results/ed_summary.csv"
    with reference_file.open() as handle:
        reference = {int(r["L"]): r for r in csv.DictReader(handle) if float(r["h"]) == FIELD}
    for row in rows:
        if row["s"] == 1 and row["L"] in (12, 16):
            ref = reference[row["L"]]
            assert abs(row["E0"]/row["L"] - float(ref["energy_per_site"])) < 1e-10
            assert abs(row["gap1"] - float(ref["gap1"])) < 1e-10
            assert abs(row["neel_squared"] - float(ref["Neel2"])) < 1e-10
            assert abs(row["chirality_squared"] - float(ref["chirality2"])) < 1e-10
    (HERE / "path_rings.json").write_text(json.dumps(rows, indent=2) + "\n")
