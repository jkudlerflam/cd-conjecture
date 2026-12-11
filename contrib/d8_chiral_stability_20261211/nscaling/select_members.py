"""Pick chiral members from the e-scans (logs/scan_n*_*.log, all lines merged).
 A ("max-F"): among scanned e with F = max F, the one with the largest non-forward quartic chord.
 B ("plateau"): smallest e from which F stays constant over the rest of the scan and the chord falls by 10 per decade
   of u (q proportional to chi: the reciprocal Cooper resonance is restored as chi -> 0).
Writes data/members.json."""
import json, glob, re
from collections import defaultdict
from chiral_members import HERE

scans = defaultdict(dict)
for f in glob.glob(str(HERE / "logs" / "scan_n*.log")):
    m = re.search(r"scan_n(\d+)b?_(pi3|101)", f)
    n, b = int(m.group(1)), {"pi3": "pi/3", "101": "101/100"}[m.group(2)]
    for line in open(f):
        try:
            r = json.loads(line)
        except Exception:
            continue
        scans[(n, b)][r["e"]] = r
out = []
for (n, b), S in sorted(scans.items()):
    es = sorted(S)
    Fmax = max(S[e]["F"] for e in es)
    cand = [e for e in es if S[e]["F"] == Fmax]
    eA = max(cand, key=lambda e: S[e]["chord_min_no_doubles"] or 0)
    eB = None
    for i, e in enumerate(es[:-2]):
        tail = es[i:]
        if all(S[x]["F"] == S[e]["F"] for x in tail) and all(
                S[x]["chord_min_no_doubles"] and 0.05 < S[y]["chord_min_no_doubles"] / S[x]["chord_min_no_doubles"] < 0.2
                for x, y in zip(tail, tail[1:]) if y == x + 1):
            eB = e
            break
    rec = dict(n=n, beta=b, e_range=[es[0], es[-1]], F_max=Fmax, e_A=eA, A=S[eA],
               e_B=eB, B=S[eB] if eB is not None else None,
               F_of_e={e: S[e]["F"] for e in es})
    out.append(rec)
    print(n, b, "Fmax", Fmax, "A: e=%d q=%.2e vmin=%.1e" % (eA, S[eA]["chord_min_no_doubles"], S[eA]["v_min"]),
          "B:", (eB, S[eB]["F"], "%.2e" % S[eB]["chord_min_no_doubles"], "%.1e" % S[eB]["v_min"]) if eB is not None else None)
json.dump(out, open(HERE / "data" / "members.json", "w"), indent=1)
