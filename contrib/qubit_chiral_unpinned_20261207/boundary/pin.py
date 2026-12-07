"""Finite, open-chain DMRG with chirality fields on the two end plaquettes."""

import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
from tenpy.algorithms import dmrg
from tenpy.networks.mps import MPS

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "d2_xy_yx_chirality_imps_20261118" / "scripts"))
import ims


H_FIELD = 1.755
DELTA = 0.125
ETA = 0.10


class EndPinnedChain(ims.Chain):
    def init_terms(self, params):
        super().init_terms(params)
        end_field = params.get("end_field", 0.0)
        for first in (0, self.lat.N_sites - 4):
            first_strength = -end_field * (-1) ** first / 2
            for j, strength in ((first, first_strength), (first + 1, -first_strength)):
                self.add_coupling_term(strength, j, j + 2, "Sigmax", "Sigmay")
                self.add_coupling_term(-strength, j, j + 2, "Sigmay", "Sigmax")


def model(length, eta):
    return EndPinnedChain(dict(kind="target", frame="orig", L=length, h=H_FIELD, d=DELTA,
                               eps=0., epsB=0., end_field=eta, bc_MPS="finite", bc_x="open"))


def initial_state(chain, length, parity):
    seed = 127000 + 2 * length + parity
    down = np.random.default_rng(seed).random(length) < 0.32
    if np.count_nonzero(down) % 2 != parity:
        down[0] = ~down[0]
    spins = ["down" if active else "up" for active in down]
    return MPS.from_product_state(chain.lat.mps_sites(), spins, bc="finite", dtype=complex)


def observables(psi, chain, length):
    entropy = psi.entanglement_entropy()
    kappa = [-4.0 * ims.nnn(psi, j, "Sp", "Sm").imag for j in range(length - 2)]
    order = [(-1)**j * (kappa[j] - kappa[j + 1]) / 2 for j in range(length - 3)]
    mid = (length - 4) // 2
    return dict(energy=float(chain.H_MPO.expectation_value(psi).real),
                order_profile=order, entropy_profile=entropy.tolist(),
                q_mid=order[mid], q_central5=float(np.mean(order[mid - 2:mid + 3])),
                entropy_mid=float(entropy[length // 2 - 1]), chi_used=int(max(psi.chi)))


def stage(psi, chain, length, chi, sweeps, initial=False):
    opts = dict(trunc_params=dict(chi_max=chi, svd_min=1e-13), mixer=initial,
                min_sweeps=3, max_sweeps=sweeps, N_sweeps_check=1, max_E_err=3e-11,
                max_S_err=3e-7, max_trunc_err=1.0,
                lanczos_params=dict(N_min=2, N_max=30, E_tol=1e-13, P_tol=1e-12))
    if initial:
        opts["mixer_params"] = dict(amplitude=1.e-5, decay=2., disable_after=3)
    start = time.monotonic()
    engine = dmrg.TwoSiteDMRGEngine(psi, chain, opts)
    engine.run()
    psi.canonical_form()
    row = observables(psi, chain, length)
    stats = engine.sweep_stats
    row.update(chi=chi, sweeps=engine.sweeps, seconds=time.monotonic() - start,
               last_sweep_dE=float(abs(stats["E"][-1] - stats["E"][-2])),
               last_sweep_dSmean=float(abs(stats["S"][-1] - stats["S"][-2])),
               last_sweep_max_trunc=float(stats["max_trunc_err"][-1]))
    return row


def dense_check(pin_strength):
    length = 8
    I = np.eye(2)
    X = np.array([[0, 1], [1, 0]])
    Y = np.array([[0, -1j], [1j, 0]])
    Z = np.diag([1, -1])

    def term(operators):
        value = np.ones((1, 1))
        for site in range(length):
            value = np.kron(value, operators.get(site, I))
        return value

    def k(j):
        return term({j: X, j + 2: Y}) - term({j: Y, j + 2: X})

    q = [(-1)**j * (k(j) - k(j + 1)) / 2 for j in range(length - 3)]
    base = sum(-H_FIELD * term({j: Z}) for j in range(length)).astype(complex)
    for j in range(length - 1):
        base += (9 * term({j: X, j + 1: Y}) + 7 * term({j: Y, j + 1: X})) / 16
        base += term({j: Z, j + 1: Z})
    checks = []
    for eta in (pin_strength, -pin_strength):
        dense = base - eta * (q[0] + q[-1])
        chain = model(length, eta)
        for parity in (0, 1):
            idx = [s for s in range(2**length) if s.bit_count() % 2 == parity]
            block = np.ix_(idx, idx)
            eigenvalues, eigenvectors = np.linalg.eigh(dense[block])
            ground = eigenvectors[:, 0]
            exact_q = [float(np.vdot(ground, o[block] @ ground).real) for o in q]
            psi = initial_state(chain, length, parity)
            measured = stage(psi, chain, length, 24, 8, initial=True)
            qerr = float(np.max(np.abs(np.array(measured["order_profile"]) - exact_q)))
            eerr = abs(measured["energy"] - eigenvalues[0])
            if max(eerr, qerr) > 2e-8:
                raise ValueError(f"dense check failed: {eta=} {parity=} {eerr=} {qerr=}")
            checks.append(dict(eta=eta, parity=parity, energy=float(eigenvalues[0]),
                               exact_q=exact_q, energy_error=eerr, max_order_error=qerr))
    return checks


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def worker(length, parity, eta, out):
    chain = model(length, eta)
    psi = initial_state(chain, length, parity)
    rows = []
    for chi, sweeps in ((32, 9), (64, 7), (96, 6)):
        row = stage(psi, chain, length, chi, sweeps, initial=not rows)
        rows.append(row)
        save(out / f"L{length}_p{parity}.json", dict(L=length, parity=parity, eta=eta, stages=rows))
        print(f"L={length} parity={parity} chi={chi} E={row['energy']:.10f} "
              f"q={row['q_mid']:.6f} S={row['entropy_mid']:.6f} seconds={row['seconds']:.1f}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--eta", type=float, default=ETA)
    parser.add_argument("--sectors", default="32:0,32:1,48:0,48:1,64:0,64:1",
                        help="comma-separated length:parity pairs")
    args = parser.parse_args()
    destination = args.destination.resolve()
    destination.mkdir(exist_ok=True, parents=True)
    save(destination / "dense_check.json", dense_check(args.eta))
    print("Dense Pauli check passed for both signs and both parities.", flush=True)
    sectors = [tuple(map(int, entry.split(":"))) for entry in args.sectors.split(",")]
    with ProcessPoolExecutor(max_workers=min(len(sectors), int(os.getenv("SLURM_CPUS_PER_TASK", "1")))) as pool:
        tasks = [pool.submit(worker, length, parity, args.eta, destination) for length, parity in sectors]
        for task in as_completed(tasks):
            task.result()
