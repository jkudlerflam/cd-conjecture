"""(1) Velocity hierarchy of the chiral d = 8 members; (2) projected t^14 vertex by channel, in units of v.

Inputs (read only): ../nscaling/data/fermi_chiral_*.json (Fermi data, rails D = 4^(n+4), beta = pi/3 unless named),
../nscaling/data/model_chiralrail_n*.json (exact / arb t^14 junction H4), ../nscaling/data/tc_*.json (C2 induced).
Output: data/velocities.json, data/vertex_channels.json.  Runtime: ~10 s.

Dimensionless vertex (same as d8_fragility rg): Gam_abcd / (2 pi (|v_a v_b v_c v_d|)^(1/4)), per t^2.
Channels for a<b, c<d:
  forward g2  {a,b}={c,d}, opposite chirality;   forward g4  {a,b}={c,d}, same chirality
  LR<-LR non-forward (pair tunnelling / Cooper / exchange-type, includes partner Cooper and k<->pi-k chords)
  RR<-RR / LL<-LL non-forward;   RR<-LL (umklapp-like)
Each split into 'kept' (mismatch < Lambda, enters the RG) and 'oscillating' (mismatch >= Lambda).
Also by microscopic origin: tier-0 c01 n_R0 n_R1 only; all one-cell (right- or left-only) monomials; cross-junction monomials.
"""
import sys, json, glob, re
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
NS = HERE.parent / "nscaling" / "data"
sys.path.insert(0, str(HERE.parents[1] / "d8_fragility_20261211" / "rg"))
from apply import load_fermi, model_terms  # noqa: E402

MODELS = {2: "model_chiralrail_n2.json", 3: "model_chiralrail_n3.json", 4: "model_chiralrail_n4_arb.json",
          5: "model_chiralrail_n5_arb.json"}


def velocities():
    out = []
    for f in sorted(glob.glob(str(NS / "fermi_chiral_*.json"))):
        d = json.load(open(f))
        v = np.abs(np.array(d["v"]))
        w = np.array(d["weights"])
        orb = w.argmax(1)
        out.append(dict(member=d["name"], n=int(d["n"]), e=int(d["e"]), beta=d["beta"], F=d["F"],
                        abs_T00_lambda2g2=float(d["abs_T00"]), v_min=float(v.min()), v_max=float(v.max()),
                        vmin_over_vmax=float(v.min() / v.max()), fermi_orbital=sorted(set(int(o) for o in orb)),
                        w_fermi_orbital_min=float(w[np.arange(len(w)), orb].min()),
                        w0_max=float(w[:, 0].max()), w1_max=float(w[:, 1].max()) if w.shape[1] > 1 else None,
                        last_T_diag=None))
    out.sort(key=lambda r: (r["n"], r["e"]))
    return out


def channels(fs, G):
    P = fs.P
    D = np.abs(fs.dimless(G))
    s = fs.s
    res = {}
    for a in range(P):
        for b in range(a + 1, P):
            for c in range(P):
                for d in range(c + 1, P):
                    if {a, b} == {c, d}:
                        key = "forward_g2" if s[a] != s[b] else "forward_g4"
                    else:
                        o = "".join(sorted("R" if s[x] > 0 else "L" for x in (a, b)))
                        i = "".join(sorted("R" if s[x] > 0 else "L" for x in (c, d)))
                        if o == "LR" and i == "LR":
                            key = "LR<-LR"
                        elif o == i:
                            key = o + "<-" + i
                        else:
                            key = "RR<->LL"
                        key += "_kept" if fs.mis[a, b, c, d] < fs.Lambda else "_osc"
                    res[key] = max(res.get(key, 0.0), float(D[a, b, c, d]))
    return res


def vertex_table():
    out = []
    for f in sorted(glob.glob(str(NS / "fermi_chiral_n[2-5]_e*_bpi_3.json"))):
        fs, fd = load_fermi(f)
        n = int(fd["n"])
        two, _, md = model_terms(NS / MODELS[n])
        cell = lambda t: {m[0] for m in t[1:]}
        tier0 = [t for t in two if sorted([t[1], t[2]]) == [(1, 0), (1, 1)] and sorted([t[3], t[4]]) == [(1, 0), (1, 1)]]
        onecell = [t for t in two if len(cell(t)) == 1]
        cross = [t for t in two if len(cell(t)) == 2]
        rec = dict(member=fd["name"], n=n, e=int(fd["e"]), F=fd["F"], v_min=float(fs.av.min()), v_max=float(fs.av.max()),
                   Lambda=fs.Lambda, c01_over_absT00=sum(t[0] for t in tier0),
                   max_abs_cross_coef=max(abs(t[0]) for t in cross), max_abs_onecell_coef=max(abs(t[0]) for t in onecell))
        for nm, terms in [("all", two), ("tier0", tier0), ("onecell", onecell), ("cross", cross)]:
            rec["per_t2_" + nm] = channels(fs, fs.gamma_from_twobody(terms))
        out.append(rec)
        print(json.dumps(rec), flush=True)
    return out


if __name__ == "__main__":
    V = velocities()
    json.dump(V, open(HERE / "data" / "velocities.json", "w"), indent=1)
    for r in V:
        print(r["member"], r["F"], "%.2e %.2e %.3f" % (r["v_min"], r["v_max"], r["vmin_over_vmax"]), r["fermi_orbital"],
              "%.2e %.2e" % (r["w0_max"], r["w1_max"] or 0))
    T = vertex_table()
    json.dump(T, open(HERE / "data" / "vertex_channels.json", "w"), indent=1)
