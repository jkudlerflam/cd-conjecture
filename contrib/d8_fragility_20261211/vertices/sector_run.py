"""Memory-lean run: H4 conserves payload number, so compute it one particle-number sector at a time
(arb ball arithmetic) and save each sector's entries (decimal strings) to sectors_<member>/N<k>.json.
usage: python3 sector_run.py MEMBER PREC [k...]"""
import json, sys, time
from pathlib import Path
from junction import MEMBERS, Member
HERE = Path(__file__).resolve().parent
name, prec = sys.argv[1], int(sys.argv[2])
mem = Member(**MEMBERS[name], prec=prec)
m = 2 * mem.N
ks = [int(a) for a in sys.argv[3:]] or list(range(m + 1))
out = HERE / f"sectors_{name}"; out.mkdir(exist_ok=True)
dig = int(prec * 0.30103) - 5
for k in ks:
    f = out / f"N{k}.json"
    if f.exists():
        continue
    t0 = time.time()
    cols = {i for i in range(2 ** m) if bin(i).count("1") == k}
    r = mem.run(check=False, log=lambda s: print(f"N={k}", s, flush=True), cols=cols)
    h4 = r["h4"]
    ent = {}
    maxrad = "0"
    for i in cols:
        for j in cols:
            v = h4[i, j]
            if not v.is_zero():
                ent[f"{i},{j}"] = v.mid().str(dig, radius=False)
                rr = v.rad()
                if rr > maxrad_val if (maxrad_val := globals().get("_mr")) is not None else True:
                    globals()["_mr"] = rr
    f.write_text(json.dumps({"k": k, "entries": ent, "max_radius": str(globals().get("_mr")), "runtime_s": time.time() - t0}))
    print(f"N={k} done {time.time()-t0:.0f}s, {len(ent)} entries", flush=True)
