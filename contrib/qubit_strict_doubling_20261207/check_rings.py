"""Compare the saved ring levels with direct Pauli matrices and exact controls."""
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh

from codex.work_C143.ed import bond, ham_sparse, momentum_projector


HERE = Path(__file__).resolve().parent


def read_rings():
    rows = []
    for path in sorted(HERE.glob("rings_*.json")):
        rows.extend(json.loads(path.read_text()))
    by_length = {row["L"]: row for row in rows}
    assert len(by_length) == len(rows)
    return by_length


def direct_state(hamiltonian, length, parity, momentum):
    basis = momentum_projector(length, momentum).tocsc()
    words = basis.indices[basis.indptr[:-1]]
    keep = [int(word).bit_count() % 2 == parity for word in words]
    basis = basis[:, keep]
    block = basis.conj().T @ hamiltonian @ basis
    energies, vectors = eigh(block.toarray(), subset_by_index=(0, 0))
    return energies[0], basis @ vectors[:, 0]


def physical_order_image(state, length):
    words = np.arange(2**length)
    image = np.zeros_like(state)
    for j in range(length):
        a, b = length - 1 - j, length - 1 - ((j+2) % length)
        amplitude = 2j * (((words >> a) & 1) - ((words >> b) & 1))
        image[words ^ (1 << a) ^ (1 << b)] += (-1)**j * amplitude * state / length
    return image


def exact_checks(rows):
    # The production run used a rotated frame. These bonds are in the
    # physical frame, with the literal XY and YX coefficients.
    physical = bond([[0, 9/16, 0], [7/16, 0, 0], [0, 0, 1]], B=(0, 0, -1.755))
    ising = bond(np.diag([1, 0, 0]), B=(0, 0, -1))
    for length in range(8, 12):
        initial = np.random.default_rng(4100+length).normal(size=2**length)
        exact_ising = -2 / (np.sin(np.pi/(2*length)) if length % 2 == 0
                            else np.tan(np.pi/(2*length)))
        ising_energy = eigsh(ham_sparse(ising, length), k=1, which="SA", v0=initial,
                             return_eigenvectors=False)[0]
        np.testing.assert_allclose(ising_energy, exact_ising, rtol=0, atol=1e-10)
        original = ham_sparse(physical, length)
        lowest = eigsh(original, k=1, which="SA", v0=initial,
                       return_eigenvectors=False, tol=1e-13)[0]
        row = rows[length]
        np.testing.assert_allclose(lowest, row["E0"], rtol=0, atol=1e-10)
        if length % 2:
            continue
        for entry in row["ground_blocks"]:
            parity, k = entry["parity"], entry["k"]
            energy, state = direct_state(original, length, parity, k)
            partner_e, partner = direct_state(original, length, parity, (k+length//2) % length)
            image = physical_order_image(state, length)
            computed = [energy, partner_e-energy, abs(np.vdot(partner, image)),
                        np.vdot(image, image).real]
            saved = [row["E0"], entry["pi_gap"], entry["pi_matrix_element"], entry["chirality_squared"]]
            np.testing.assert_allclose(computed, saved, rtol=0, atol=1e-10)
    print("Raw Pauli ground energies L=8–11, chirality form factors L=8,10, and critical Ising controls passed.")


def main():
    rows = read_rings()
    exact_checks(rows)
    print("Odd L  E_odd - mean(E_even)      Even L  same-parity pi gap  |chirality matrix element|")
    for length in sorted(rows):
        data = rows[length]
        assert data["dimension"] == 2**length and data["max_residual"] < 2e-8
        if length % 2 and length-1 in rows and length+1 in rows:
            delta = data["E0"] - (rows[length-1]["E0"] + rows[length+1]["E0"])/2
            print(f"{length:5d}  {delta:+.10f}")
        elif length % 2 == 0:
            entry = data["ground_blocks"][0]
            print(f"{'':31s} {length:5d}  {entry['pi_gap']:.10f}           {entry['pi_matrix_element']:.10f}")


if __name__ == "__main__":
    main()
