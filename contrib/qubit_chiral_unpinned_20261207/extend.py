"""Finite-chain convergence extension for the unpinned h=1.755 calculation."""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from threadpoolctl import threadpool_limits

from check import BASE_SEED, DELTA, FIELD, dense_validation, mpo, observe, z


def write_record(path, data):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(data, indent=2) + "\n")
    temporary.replace(path)


def run_sector(task):
    length, parity, deadline, outdir = task
    output = outdir / f"L{length}_P{parity}.json"
    checkpoint = Path("checkpoints") / f"L{length}_P{parity}.npz"
    seed = BASE_SEED + 10 * length + parity
    model = mpo(length)
    psi = z.random_mps(length, parity, D0=8, seed=seed)
    record = dict(L=length, parity=parity, delta=DELTA, h=FIELD, seed=seed, stages=[])
    for chi, maximum in ((32, 5), (64, 5), (96, 5), (128, 18)):
        # Measure actual final-state energy, entropy and chirality on every
        # mixer-free sweep. Record changes as an independent stopping check.
        steps = []
        last = {}
        warm = [dict(chi=chi, alpha=a, res_tol=1e-7) for a in (1e-4, 1e-5)] if chi == 32 else []
        fixed = dict(chi=chi, alpha=0, res_tol=1e-9, maxit=180)

        def monitor(state, history):
            row = history[-1]
            if row["alpha"] != 0:
                return
            obs = observe(state, model)
            rec = dict(energy=obs["energy"], entropy=obs["Sbar"], tail=obs["corr"][-1]["C"],
                       max_local_residual=row["res_max"], discarded=row["trunc"], seconds=row["t"])
            if steps:
                rec["dE"] = abs(obs["energy"] - last["energy"])
                rec["dS"] = abs(obs["Sbar"] - last["Sbar"])
                rec["dC"] = max(abs(x["C"] - y["C"]) for x, y in zip(obs["corr"], last["corr"]))
            rec["settled"] = (len(steps) >= 3 and rec.get("dE", 1) < 2e-9
                              and rec.get("dS", 1) < 2e-5 and rec.get("dC", 1) < 2e-5)
            steps.append(rec)
            last.update(obs)
            if chi == 128:
                print("sweep", length, parity, chi, len(steps), "energy", rec["energy"],
                      "C", rec["tail"], "settled", rec["settled"], flush=True)

        def enough(_):
            return steps[-1]["settled"] or time.monotonic() >= deadline

        psi, _ = z.dmrg(psi, model, warm + [fixed] * maximum, ckpt=monitor, stop=enough)
        variance, energy = z.variance(psi, model)
        assert abs(energy - last["energy"]) < 1e-9
        stage = dict(chi=chi, history=steps, variance=variance, **last)
        record["stages"].append(stage)
        write_record(output, record)
        psi.save(checkpoint)
        print("stage", length, parity, chi, len(steps), "variance", variance,
              "energy", energy, "C", last["corr"][-1]["C"], flush=True)
        if time.monotonic() >= deadline:
            break
    return (length, parity, chi)


if __name__ == "__main__":
    outdir = Path(sys.argv[1])
    Path("checkpoints").mkdir(exist_ok=True)
    with threadpool_limits(limits=1):
        write_record(outdir / "validation.json", dense_validation())
        deadline = time.monotonic() + 21 * 60
        tasks = [(length, p, deadline, outdir) for length in (80, 64, 48) for p in (0, 1)]
        cpus = int(os.getenv("SLURM_CPUS_PER_TASK", "1"))
        with ProcessPoolExecutor(max_workers=min(cpus, len(tasks))) as pool:
            print("final", list(pool.map(run_sector, tasks)), flush=True)
