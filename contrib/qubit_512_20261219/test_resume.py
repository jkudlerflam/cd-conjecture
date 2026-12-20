"""Small local regression for the exact resume paths used at L=512."""
import copy
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
from resume import run, digest, resume


def compare(a, b):
    for k in ("S", "n", "E_check_phys", "variance", "Sbar6", "Sbar12"):
        np.testing.assert_allclose(a[k], b[k], rtol=0, atol=1e-10)


def test_resume():
    with TemporaryDirectory() as work:
        d = Path(work)
        out = d / "out"
        plan = dict(tag="trial", model=dict(name="p153c"), L=32, P=0, init="rand:77:8",
                    seed=77, ladder=[[8, 2, 2, 1e-8, 0.0001], [16, 2, 2, 1e-9, 0.]],
                    var_chi=16, measure=True)
        baseline = run.run_one(plan, out, d / "both")
        short = copy.deepcopy(plan)
        short["ladder"][-1][1:3] = [1, 1]
        ref = run.run_one(short, out, d / "single")
        root = d / "split"
        ck = root / "trial"
        f = ck / "mps.npz"
        for j in range(2):
            class Stop(run.Checkpointer):
                def hook(self, mps, rec):
                    if rec["pos"] == [1, j]:
                        self.deadline = 0
                    return super().hook(mps, rec)

            with patch.object(run, "Checkpointer", Stop):
                try:
                    run.run_one(plan, out, root)
                except SystemExit as e:
                    assert e.code == 75
                else:
                    raise AssertionError("missing mid-sweep stop")
            sha = digest(f)
            try:
                resume(plan, root, out, "stale", j)
            except RuntimeError as e:
                assert "since audit" in str(e)
            else:
                raise AssertionError("bad digest accepted")
            resume(plan, root, out, sha, j)
            _, row, mid, _, fmt = run.load_checkpoint(ck, False)
            assert fmt == 2 and mid is None and row["run"] == plan
            if j == 0:
                assert row["pos"] == [1, 1] and row["status"] == "running"
                s = json.loads((out / "trial_onepass.json").read_text())["snapshot"]
                compare(s, ref["stages"][-1])
            else:
                assert row["pos"] == [2, 0] and row["status"] == "done"
                compare(row["stages"][-1], baseline["stages"][-1])
        print("PASS stale metadata, one-sweep snapshot and intact second sweep")


if __name__ == "__main__":
    test_resume()
