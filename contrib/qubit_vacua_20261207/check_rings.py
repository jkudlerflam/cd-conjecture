"""Ground-state multiplicity on complete periodic qubit rings at phase 1.53."""
import json
from pathlib import Path

from contrib.d2_central_charge_20261110.spectrum import build, orbits
from contrib.d2_dmrg_priority_20261109 import check_ed
import numpy as np
from scipy.linalg import eigh


ROOT = Path(__file__).resolve().parents[2]
TUNING = ROOT / "codex/work_C190/typhon_out/outA/tune/p153_n316.json"
CHIRALITY_DATA = ROOT / "contrib/qubit_ir_cft_team_20261123/evidence/ring_spectra.json"
TOL = 1e-9


def ring_levels(length, couplings):
    levels = []
    total_dimension = 0
    worst_residual = 0.0
    for parity in (0, 1):
        basis = orbits(length, parity)
        for momentum in range(length):
            block, _ = build(length, momentum, couplings, basis)
            size = block.shape[0]
            total_dimension += size
            energies, vectors = eigh(block.toarray(), subset_by_index=(0, min(1, size - 1)))
            residuals = np.linalg.norm(block @ vectors - vectors * energies, axis=0)
            worst_residual = max(worst_residual, max(residuals))
            levels.extend((energy, parity, momentum) for energy in energies)
    assert total_dimension == 2**length
    assert worst_residual < TOL / 10
    return sorted(levels), worst_residual


def check_direct(length, couplings, levels):
    """Compare the two lowest levels and the ground-state labels in a full spin basis."""
    direct = check_ed.build(length, {**couplings, "D": couplings["Dz"]}, periodic=True)
    energies, vectors = eigh(direct.toarray(), subset_by_index=(0, 1))
    np.testing.assert_allclose(energies, [row[0] for row in levels[:2]], atol=1e-11, rtol=0)
    _, parity, momentum = levels[0]
    ground = vectors[:, 0]
    words = np.arange(2**length)
    translated = (words >> 1) | ((words & 1) << (length - 1))
    phase = np.vdot(ground[translated], ground)
    assert abs(phase - np.exp(2j * np.pi * momentum / length)) < TOL
    signs = np.array([(-1)**int(word).bit_count() for word in words])
    assert abs(np.vdot(ground, signs * ground) - (-1)**parity) < TOL


def check_chirality_spectra():
    """Compare with the four-term ground manifolds after the uniform on-site rotation."""
    couplings = dict(Jx=0.5, Jy=-0.5, Dz=3 / 32, Jz=1, hz=-1.783)
    for ring in json.loads(CHIRALITY_DATA.read_text())["rings"]:
        levels, _ = ring_levels(ring["L"], couplings)
        energy = levels[0][0]
        manifold = sorted((p, m) for e, p, m in levels if e - energy < TOL)
        reference = sorted((p, m) for p, m, _ in ring["ground_multiplet"])
        assert abs(energy - ring["E0"]) < 1e-11 and manifold == reference


def main():
    hopping = np.exp(1.53j) / 80
    fields = {"p153c": -19.97589125, "p153_n316": json.loads(TUNING.read_text())["hz"]}
    check_chirality_spectra()
    print("point       L  parity  k*L/(2pi)       E1-E0    gap at k+pi    max residual")
    for name, field in fields.items():
        couplings = dict(Jx=(1 + hopping.real) / 2, Jy=(-1 + hopping.real) / 2,
                         Dz=hopping.imag / 2, Jz=10, hz=field)
        for length in range(6, 17):
            levels, residual = ring_levels(length, couplings)
            energy, parity, momentum = levels[0]
            gap = levels[1][0] - energy
            # Two levels per block suffice to distinguish one ground state from two or more.
            assert gap > TOL, (name, length, levels[:2])
            if length in (7, 8):
                check_direct(length, couplings, levels)
            pi_gap = "—"
            if length % 2 == 0:
                opposite = (momentum + length // 2) % length
                partner = min(e for e, _, m in levels if m == opposite)
                pi_gap = f"{partner - energy:.9g}"
            print(f"{name:10s} {length:2d} {parity:7d} {momentum:10d}"
                  f"  {gap:12.9g}  {pi_gap:>12s}  {residual:.2g}", flush=True)


if __name__ == "__main__":
    main()
