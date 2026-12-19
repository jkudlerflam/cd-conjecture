"""Read only the existing IAS project records named in the staged plans."""
import hashlib
import json
from pathlib import Path
import sys

base = Path.home() / "cd-conjecture/ckpt/d2c2_20261211"
results = Path("../results")
seen = set()
rows = []
for plan in sys.argv[1:]:
    for run in json.loads(Path(plan).read_text())["runs"]:
        tag = run["tag"]
        if tag in seen:
            continue
        seen.add(tag)
        assert Path(tag).name == tag
        folder = base / tag
        source = folder / "record.json"
        tensor = folder / "mps.npz"
        if not source.exists():
            print(tag, "record not found", flush=True)
            continue
        raw = source.read_bytes()
        rec = json.loads(raw)
        assert rec["tag"] == tag
        for key in ["L", "P", "model", "seed"]:
            assert run[key] == rec["run"][key]
        brief = dict(tag=tag, run=run, status=rec["status"], pos=rec["pos"],
                     record_sha256=hashlib.sha256(raw).hexdigest(),
                     tensor_bytes=tensor.stat().st_size if tensor.exists() else 0,
                     last_sweep=rec["hist"][-1] if rec["hist"] else None,
                     stages=[{k:v for k,v in stage.items() if k in
                         ["chi","Sbar6","n_mid","E_check_phys","variance_per_site",
                          "sweeps","trunc","last_dE"]} for stage in rec["stages"]])
        if rec["stages"] and "corr" in rec["stages"][-1]:
            (results / (tag + ".json")).write_text(json.dumps(rec["stages"][-1]["corr"]))
        rows.append(brief)
        print(tag, brief["status"], brief["pos"], brief["tensor_bytes"],
              brief["stages"][-1] if brief["stages"] else "-", flush=True)

(results / "sources.json").write_text(json.dumps(rows, indent=1))
