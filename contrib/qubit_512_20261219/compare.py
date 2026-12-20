"""Keep lean numerical evidence and recompute finite-size diagnostics."""
import argparse
import hashlib
import json
from math import fsum, log, pi, sin, isfinite
from pathlib import Path

HERE = Path(__file__).resolve().parent
KEYS = ("chi sweeps S Sbar6 Sbar12 SbarQ c_prof_half n_mid N_tot E_phys E_check_phys "
        "trunc res variance last_dE").split()


def extract(root):
    rows = {}
    for f in sorted(root.glob("*_audit.json")):
        a = json.loads(f.read_bytes())
        r = a["record"]
        tag = r["tag"]
        assert f.name == tag + "_audit.json" and tag not in rows
        row = {k: a[k] for k in ("format", "extra_sha256", "mid", "bytes")}
        row["audit_sha256"] = hashlib.sha256(f.read_bytes()).hexdigest()
        row.update(**{k: r[k] for k in ("run", "pos", "status", "hist")})
        row["stages"] = [{k: t[k] for k in KEYS if k in t} for t in r["stages"] if t["chi"] >= 384]
        rows[tag] = row
    assert len(rows) == 6
    return rows


def save(path, rows):
    # One compact line per tag and stage, retaining full double precision.
    with path.open("w") as out:
        for k, r in sorted(rows.items()):
            out.write(json.dumps({i: x for i, x in r.items() if i != "stages"}) + "\n")
            for t in r["stages"]:
                out.write(json.dumps(dict(tag=k, stage=t)) + "\n")


def load(path):
    rows = {}
    for line in path.read_text().splitlines():
        r = json.loads(line)
        if "run" in r:
            rows[r["run"]["tag"]] = dict(r, stages=[])
        else:
            rows[r["tag"]]["stages"].append(r["stage"])
    return rows


def slope(L, S):
    cuts = range(L//4, 3*L//4+1)
    x = [log(sin(pi*l/L)) for l in cuts]
    u = [a - fsum(x)/len(x) for a in x]
    return 6*fsum(a*S[l-1] for a, l in zip(u, cuts))/fsum(a*a for a in u)


def validate(L, t):
    S = t["S"]
    assert len(S) == L-1 and all(isfinite(e) and e >= 0 for e in S)
    for k, w in (("6", 6), ("12", 12), ("Q", L//8)):
        avg = fsum(S[L//2-1-w:L//2+w])/(2*w+1)
        assert abs(t["Sbar"+k]-avg) < 2e-13
    assert abs(t["c_prof_half"]-slope(L, S)) < 2e-11
    if "variance" in t:
        assert t["variance"] > 0


def report(rows):
    stages = {}
    print("tag / chi sweeps E_check_phys Echeck-Ephys S6 S12 c_half variance/site n_mid")
    for tag, r in sorted(rows.items()):
        q = r["run"]
        L, P = q["L"], q["P"]
        model = q["model"]["name"]
        for t in r["stages"]:
            validate(L, t)
            h = [s for s in r["hist"] if s["chi"] == t["chi"]]
            assert len(h) == t["sweeps"] and h[-1]["E_phys"] == t["E_phys"]
            stages[model, L, P, t["chi"]] = t
            print(tag, t["chi"], len(h), "%.11f %+.2g %.7f %.7f %+.5f %.4g %.7f" % (
                t["E_check_phys"], t["E_check_phys"]-t["E_phys"], t["Sbar6"], t["Sbar12"],
                t["c_prof_half"], t.get("variance", float("nan"))/L, t["n_mid"]))
        if q["L"] == 512:
            print("  stored pos", r["pos"], "mid", r["mid"], "last full sweep chi, S6",
                  r["hist"][-1]["chi"], r["hist"][-1]["Sbar6"])
    print("\nmodel chi P512 P256 lower256? Eeven-Eodd(256) c6 c12 cQ")
    for (m, L, P, chi), t in sorted(stages.items()):
        if L != 512:
            continue
        pair = [stages[m, 256, p, chi] for p in range(2)]
        gap = pair[0]["E_check_phys"] - pair[1]["E_check_phys"]
        for p, b in enumerate(pair):
            c = [6*(t["Sbar"+k]-b["Sbar"+k])/log(2) for k in ("6", "12", "Q")]
            print(m, chi, P, p, int(p == (gap > 0)), "%+.6g %+.6f %+.6f %+.6f" % (gap, *c))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--extract", type=Path)
    args = ap.parse_args()
    archive = HERE / "stages.jsonl"
    if args.extract:
        save(archive, extract(args.extract))
    report(load(archive))
