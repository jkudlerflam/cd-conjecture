"""Sea self-energy and fixed-total-filling shift at first order in g², leading port.

Root locations, signed velocities and occupancy come from the high precision
certificate. Binary64 eigenspaces here only select the isolated lowest band.
"""

import argparse
from fractions import Fraction
import hashlib
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss


REPO = Path(__file__).resolve().parents[2]
CERT = REPO / "contrib/d7_larger_n_20261129/audit/certificate_n6_pilot.json"
PHYSICAL = REPO / "contrib/d7_microscopic_checks_20261129/data/cooper/n6_reciprocal.json"


def real_matrix(record):
    assert np.count_nonzero(record["imag"]) == 0
    return np.array(record["real"])


def leading_symbol(cert):
    controls = cert["controls"]
    n = controls["n"]
    assert n == 6 and controls["kappaL"][1] == controls["kappaR"][1] == "0"
    kappa_l, kappa_r = (float(controls[key][0]) for key in ("kappaL", "kappaR"))
    w = 2 / (n+2) * np.sin(np.pi * np.arange(1, n+2) / (n+2))**2
    onsite = np.diag([float(controls["mu"]) + float(controls["eta"]) * sum(w[i+1:]) for i in range(n)])
    for i in range(n-1):
        onsite[i, i+1] = onsite[i+1, i] = kappa_l * sum(w[i+2:]) + kappa_r * sum(w[:i+1])
    hop = np.array([[float(Fraction(x)) for x in row] for row in cert["T_dyadic_centre"]])
    return onsite, hop


def modes(k, onsite, hop):
    phase = np.exp(1j * k)
    h = onsite + phase[:, None, None]*hop + phase.conj()[:, None, None]*hop.T
    energies, vectors = np.linalg.eigh(h)
    spin = vectors[:, :, 0]
    gap = np.min(energies[:, 1] - energies[:, 0])
    assert gap > 0.04
    return np.hstack((spin, phase[:, None]*spin)), gap


def self_energy(order, root_waves, intervals, onsite, hop, w):
    ab = np.array(list(combinations(range(2*len(onsite)), 2))).T
    a, b = ab
    # W_{ab;cd} in the full index convention is antisymmetric in each pair.
    ext = np.zeros((2*len(onsite),)*4)
    for i, j, s in [(a, b, 1), (b, a, -1)]:
        for k, l, t in [(a, b, 1), (b, a, -1)]:
            ext[i[:, None], j[:, None], k, l] = s*t*w
    nodes, wg = leggauss(order)
    pts = np.concatenate([(hi+lo)/2 + (hi-lo)/2*nodes for lo, hi in intervals])
    weights = np.concatenate([wg*(hi-lo)/(4*np.pi) for lo, hi in intervals])
    positive, gap = modes(pts, onsite, hop)
    waves = np.vstack((positive, positive.conj()))
    weights = np.tile(weights, 2)
    d = waves.T @ (weights[:, None]*waves.conj())
    hf = np.einsum("abcd,db->ac", ext, d)
    assert np.max(abs(hf-hf.conj().T)) < 1e-14
    hf_energy = np.einsum("ia,ab,ib->i", root_waves.conj(), hf, root_waves)
    # A direct sum of diagonal two-particle matrix elements at the same nodes
    # checks the ordering and normalization in the density contraction.
    direct = []
    for row in root_waves:
        exterior = row[a]*waves[:, b] - row[b]*waves[:, a]
        diagonal = np.sum((exterior.conj() @ w) * exterior, axis=1)
        direct.append(np.dot(weights, diagonal))
    assert max(np.max(abs(hf_energy.imag)), np.max(abs(hf_energy-direct))) < 1e-14
    return hf_energy.real, dict(order=order, direct_wedge_discrepancy=float(np.max(abs(hf_energy-direct))),
                                 trace_density=float(np.trace(d).real),
                                 minimum_sampled_band_separation_tau=float(gap))


def run():
    cert = json.loads(CERT.read_text())
    raw, = json.loads(PHYSICAL.read_text())["cases"]
    assert cert["simple_real_momenta"] == 10 and cert["reciprocal"]
    roots = sorted((x for x in cert["roots"] if x["k"] > 0), key=lambda x: x["k"])
    assert all(x["band_inertia"] == dict(negative=0, positive=5, zero=1) for x in roots)
    k = np.array([x["k"] for x in roots])
    speed = np.array([x["physical_slope_decimal"] for x in roots])
    signs = np.sign(speed)
    assert signs.tolist() == [-1, 1, -1, 1, -1]
    intervals = [(k[0], k[1]), (k[2], k[3]), (k[4], np.pi)]
    filling = sum(hi-lo for lo, hi in intervals)/np.pi
    n = cert["controls"]["n"]
    onsite, hop = leading_symbol(cert)
    root_waves, _ = modes(k, onsite, hop)
    alpha = raw["alpha4"]
    w = real_matrix(raw["order4"]["quartic"]) / alpha
    h4 = real_matrix(raw["order4"]["one_particle"]) / alpha
    assert w.shape == (66, 66) and h4.shape == (12, 12)
    assert max(np.max(abs(w-w.T)), np.max(abs(h4-h4.T))) < 1e-13
    vacuum_shift = np.einsum("ia,ab,ib->i", root_waves.conj(), h4, root_waves)
    local4 = real_matrix(raw["combined_onsite4_over_alpha4"])
    hop4 = real_matrix(raw["T4_over_alpha4"])
    phase = np.exp(1j*k)[:, None, None]
    h4_bloch = local4 + phase*hop4 + phase.conj()*hop4.T
    folded = np.einsum("ia,iab,ib->i", root_waves[:, :n].conj(), h4_bloch, root_waves[:, :n])
    assert max(np.max(abs(vacuum_shift-folded)), np.max(abs(vacuum_shift.imag))) < 1e-13
    quadrature = []
    previous = None
    for order in (16, 32, 64):
        sea, checks = self_energy(order, root_waves, intervals, onsite, hop, w)
        checks["change_from_previous_order"] = None if previous is None else float(np.max(abs(sea-previous)))
        assert abs(checks["trace_density"]-2*filling) < 1e-12
        quadrature.append(checks)
        previous = sea
    assert quadrature[-1]["change_from_previous_order"] < 1e-13
    shift = vacuum_shift.real + sea
    mean = np.average(shift, weights=1/abs(speed))
    fixed = (mean-shift)/speed
    ungated = -shift/speed
    assert abs(np.dot(signs, fixed)) < 1e-12 * max(abs(fixed))
    return dict(
        sources_sha256={str(p.relative_to(REPO)): hashlib.sha256(p.read_bytes()).hexdigest() for p in (CERT, PHYSICAL)},
        units="tau=lambda^2*g^2*v0^4. Entries below use cell momentum and payload particle number.",
        filling_at_zero_order=filling, positive_occupied_intervals=intervals, k_positive=k.tolist(),
        signed_slopes_tau=speed.tolist(), vacuum_one_body_per_g2_tau=vacuum_shift.real.tolist(),
        filled_sea_Hartree_Fock_per_g2_tau=sea.tolist(), total_self_energy_per_g2_tau=shift.tolist(),
        fixed_filling_thermodynamic_chemical_potential_shift_per_g2_tau=mean,
        fixed_filling_positive_k_derivative_by_g2=fixed.tolist(),
        fixed_bare_controls_fixed_zero_energy_positive_k_derivative_by_g2=ungated.tolist(),
        fixed_zero_energy_payload_density_derivative_by_g2=float(np.dot(signs, ungated)/np.pi),
        fixed_filling_residual_relative_to_max_root_shift=float(abs(np.dot(signs, fixed))/max(abs(fixed))),
        folded_one_body_max_discrepancy=float(np.max(abs(folded-vacuum_shift))),
        quadrature_checks=quadrature, numpy=np.__version__)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    output = parser.parse_args().output
    output.write_text(json.dumps(run(), indent=2, allow_nan=False) + "\n")
