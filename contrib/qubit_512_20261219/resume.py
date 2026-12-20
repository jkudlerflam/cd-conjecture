"""Advance audited states by one sweep, keeping the published plans intact."""
import hashlib
import json
from pathlib import Path
import sys
import time
from unittest.mock import patch
import numpy as np

LIB = Path(__file__).resolve().parents[1] / "typhon_d2_c2_reproduction_20261211"
sys.path.insert(0, str(LIB))
import run


class SnapshotSaved(Exception):
    pass


def digest(path):
    with np.load(path, allow_pickle=False) as f:
        return hashlib.sha256(str(f["extra"]).encode()).hexdigest()


def resume(plan, root, out, expected, sweep, deadline=None):
    """Use run_one's lock, atomic writes, mid-sweep state and deadline logic."""
    load = run.load_checkpoint
    stage = len(plan["ladder"]) - 1
    chi, lo, hi, _, _ = plan["ladder"][stage]
    if (lo, hi) != (2, 2) or sweep not in (0, 1):
        raise ValueError("expected the two-sweep final stage")

    def checked(ck):
        f = Path(ck) / "mps.npz"
        stamp = f.stat()
        if digest(f) != expected:
            raise RuntimeError("checkpoint metadata changed since audit")
        state = load(ck)
        if f.stat().st_mtime_ns != stamp.st_mtime_ns:
            raise RuntimeError("checkpoint changed during load")
        _, rec, mid, _, fmt = state
        if (fmt != 2 or rec["run"] != plan or rec["pos"] != [stage, sweep]
                or rec["status"] != "running" or not mid or rec.get("pending_stage_end") is not None):
            raise ValueError("unexpected resume point")
        print("verified metadata", expected, flush=True)
        return state

    class Checkpoint(run.Checkpointer):
        def check_deadline(self, mps, rec):
            super().check_deadline(mps, rec)
            if sweep or rec["pos"] != [stage, 1]:
                return
            # run_one has saved the full checkpoint for the second sweep.
            # Measure only in memory. Never save the transformed MPS over it.
            mpo, _, _, shift = run.Z.model(plan["model"])
            r = rec["hist"][-1]
            print("measuring first sweep separately", flush=True)
            s = run.measure_state(mps, mpo, shift, plan["L"], r["E"], True, True)
            s.update(chi=chi, sweeps=1, E_phys=r["E_phys"], trunc=r["trunc"], res=r["res"])
            run.write_json(str(out / (plan["tag"] + "_onepass.json")),
                           dict(run=plan, pos=rec["pos"], snapshot=s))
            print("one pass", s["E_check_phys"], s["Sbar6"], s["variance"], flush=True)
            raise SnapshotSaved()

    with patch.object(run, "load_checkpoint", checked), patch.object(run, "Checkpointer", Checkpoint):
        try:
            final = run.run_one(plan, out, root, deadline=deadline,
                                log=lambda s: print(s, flush=True))
        except SnapshotSaved:
            return
        if not sweep or final["status"] != "done":
            raise RuntimeError("unexpected stop")


if __name__ == "__main__":
    filename, sha, sweeps = sys.argv[1:]
    row, = json.loads(Path(filename).read_text())["runs"]
    resume(row, Path.home() / "cd-conjecture/ckpt/d2c2_20261211",
           Path("../results"), sha, int(sweeps), time.time() + 19*3600)
