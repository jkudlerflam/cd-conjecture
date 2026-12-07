"""Unpinned open spin chains; both physical parities and a dense Pauli check."""
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import numpy as np
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "codex/work_C190"))
sys.path.insert(0, str(ROOT / "contrib/vdelta8_rerun_20261125/scripts/meas"))
import kappa
import z2dmrg as z

DELTA, FIELD = 1 / 8, 1.755
SIZES = (32, 48, 64)
BASE_SEED = 120700


def mpo(length):
    # The physical site rotations by j*pi/2 about Z produce these real bonds.
    bonds = [
        z.pauli_bond(Jx=(DELTA + (-1)**j) / 2, Jy=(DELTA - (-1)**j) / 2, Jz=1)
        for j in range(length - 1)
    ]
    return z.MPO(length, bonds, -FIELD * z.ZZ_)


def observe(state, model):
    length = state.L
    pairs = [(r, (length - 4 - r) // 2) for r in range(4, length // 2 + 1, 2)]
    refs = sorted({start + offset for _, start in pairs for offset in (0, 1)})
    raw, one = kappa.measure(state.M, refs)
    corr = []
    for r, i in pairs:
        j = i + r
        # q_i=(-1)^i (kappa_i - kappa_{i+1})/2, q_j likewise.
        four = [[raw[i+a][j+b] for b in (0, 1)] for a in (0, 1)]
        val = (-1)**r * (four[0][0] - four[0][1] - four[1][0] + four[1][1]) / 4
        corr.append(dict(i=i, j=j, r=r, C=val, raw=four))
    entropies = z.entropies(state)
    cuts = np.arange(1, length)
    middle = (cuts >= 3 * length / 8) & (cuts <= 5 * length / 8)
    assert abs(z.parity_expectation(state) - (-1)**state.P) < 1e-9
    return dict(energy=z.energy(state, model), corr=corr, S=entropies.tolist(),
                Sbar=float(np.mean(entropies[middle])),
                max_one_abs=2 * max(abs(v) for v in one.values()))


def dense_validation():
    length = 8
    identity, x, y, zz = z.I2, z.PX, z.PY, z.ZZ_

    def product(ops):
        a = np.ones((1, 1))
        for j in range(length):
            a = np.kron(a, ops.get(j, identity))
        return a

    h = sum(-FIELD * product({j: zz}) for j in range(length)).astype(complex)
    for j in range(length - 1):
        h += (1 + DELTA) / 2 * product({j:x, j+1:y})
        h += (1 - DELTA) / 2 * product({j:y, j+1:x})
        h += product({j:zz, j+1:zz})
    kappas = [product({j:x, j+2:y}) - product({j:y, j+2:x}) for j in range(length-2)]
    left, right = (kappas[0] - kappas[1]) / 2, (kappas[4] - kappas[5]) / 2
    model = mpo(length)
    rows = []
    for parity in (0, 1):
        indices = [i for i in range(2**length) if i.bit_count() % 2 == parity]
        ev, vec = np.linalg.eigh(h[np.ix_(indices, indices)])
        v = np.zeros(2**length, complex)
        v[indices] = vec[:, 0]
        corr = float(np.vdot(left @ v, right @ v).real)
        psi = z.random_mps(length, parity, seed=BASE_SEED + 10 * length + parity)
        psi, _ = z.dmrg(psi, model, [dict(chi=16, res_tol=1e-11)] * 3)
        obs = observe(psi, model)
        errors = dict(energy=abs(obs["energy"] - ev[0]), correlator=abs(obs["corr"][0]["C"] - corr))
        assert max(errors.values()) < 1e-8, errors
        rows.append(dict(parity=parity, exact_energy=ev[0], exact_C=corr, errors=errors))
    return rows


def sector(task):
    length, parity = task
    model = mpo(length)
    seed = BASE_SEED + 10 * length + parity
    psi = z.random_mps(length, parity, D0=8, seed=seed)
    history, measurements = [], []
    for chi in (32, 64):
        warm = [dict(chi=chi, alpha=a, res_tol=1e-7) for a in (1e-4, 1e-5)] if chi == 32 else []
        fixed = dict(chi=chi, alpha=0., res_tol=1e-9, maxit=160)

        def settled(rows):
            late = [row for row in rows if row["alpha"] == 0]
            return (len(late) >= 3 and abs(late[-1]["E"] - late[-2]["E"]) < 2e-9
                    and abs(late[-1]["Sbar6"] - late[-2]["Sbar6"]) < 2e-5)

        psi, steps = z.dmrg(psi, model, warm + [fixed] * 7, stop=settled)
        history.extend([{key: row[key] for key in ("chi", "alpha", "E", "trunc", "res_max", "t")}
                        for row in steps])
        obs = observe(psi, model)
        measurements.append(dict(chi=chi, settled=settled(steps), **obs))
        print(length, parity, chi, "E", obs["energy"], "C(end)", obs["corr"][-1]["C"],
              "settled", settled(steps), flush=True)
    return dict(L=length, parity=parity, seed=seed, history=history, measurements=measurements)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    with threadpool_limits(limits=1):
        validation = dense_validation()
        print("Dense validation", validation, flush=True)
        tasks = [(length, parity) for length in reversed(SIZES) for parity in (0, 1)]
        workers = min(3, int(os.getenv("SLURM_CPUS_PER_TASK", "1")))
        with ProcessPoolExecutor(max_workers=workers) as pool:
            rows = list(pool.map(sector, tasks))
    rows.sort(key=lambda row: (row["L"], row["parity"]))
    out.write_text(json.dumps(dict(delta=DELTA, h=FIELD, dense=validation, states=rows), indent=2) + "\n")
