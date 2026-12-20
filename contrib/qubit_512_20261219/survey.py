"""Read only the stored measurement records and restart positions."""
import hashlib
import json
from pathlib import Path
import sys
import numpy as np

LIB = Path(__file__).resolve().parents[1]/"typhon_d2_c2_reproduction_20261211"
sys.path.insert(0,str(LIB))
from run import load_checkpoint


def inspect(filename):
    plan, = json.loads(Path(filename).read_text())["runs"]
    tag = plan["tag"]
    path = Path.home()/"cd-conjecture"/"ckpt"/"d2c2_20261211"/tag
    f = path/"mps.npz"
    if not f.is_file():
        print(tag, "no mps.npz")
        return
    meta = f.stat()
    _, row, mid, rng, fmt = load_checkpoint(path,load_mps=False)
    assert row["tag"] == tag and row["run"]["model"] == plan["model"]
    for key in ("L","P","init","seed"):
        assert row["run"][key] == plan[key]
    with np.load(f,allow_pickle=False) as z:
        extra = hashlib.sha256(str(z["extra"]).encode()).hexdigest() if fmt == 2 else None
    assert f.stat().st_mtime_ns == meta.st_mtime_ns
    where = None if mid is None else [mid["state"][k] for k in ("dir","next","t")]
    audit = dict(format=fmt, bytes=meta.st_size, extra_sha256=extra, mid=where, record=row)
    dest = Path("../results")/(tag+"_audit.json")
    dest.write_text(json.dumps(audit,indent=1)+"\n")
    last = row["stages"][-1]
    print(tag, row["status"], row["pos"], where, "last stage", last["chi"],
          last["Sbar6"], "history", len(row["hist"]), "bytes",meta.st_size)


if __name__ == "__main__":
    for name in sys.argv[1:]:
        inspect(name)
