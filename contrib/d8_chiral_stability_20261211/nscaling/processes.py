"""Free Fermi data + every non-forward quartic and sextic process with its mismatch (mod 2 pi) for chiral members.
Usage: python3 processes.py n:e[:beta] [n:e[:beta] ...]   (beta default pi/3)
Writes data/fermi_<name>.json (rg/apply.load_fermi format + extras) and data/proc_<name>.json.
Quartic: psi^dag_a psi^dag_b psi_d psi_c, {a<b} != {c<d} (distinct points; spinless) and, separately, with doubles
(the theorem's unordered sums incl. a=b).  Sextic: disjoint triples {a<b<c} vs {d<e<f} (others reduce to quartic x density).
Mismatches at 60+ digits from the 50-digit Fermi momenta."""
import sys, json, itertools, time
import mpmath as mp
import numpy as np
from chiral_members import fermi, HERE

TH = (1e-2, 1e-3, 1e-4, 1e-5, 1e-6)


def chord(x):
    return abs(2 * mp.asin(mp.sin(x / 2)))  # |x| mod 2pi folded into [0, pi]


def analyse(n, e, beta):
    t0 = time.time()
    d = fermi(n, e, beta)
    name = d["name"]
    json.dump(d, open(HERE / "data" / f"fermi_{name}.json", "w"), indent=1)
    mp.mp.dps = 70
    K = [mp.mpf(x) for x in d["k_str"]]
    v = d["v"]
    P = len(K)
    lab = lambda a: ("R" if v[a] > 0 else "L") + str(a)
    pairs = list(itertools.combinations(range(P), 2))
    sums = {p: K[p[0]] + K[p[1]] for p in pairs}
    quart = []
    for p1, p2 in itertools.combinations(pairs, 2):
        q = chord(sums[p1] - sums[p2])
        quart.append((float(q), p1, p2))
    quart.sort()
    dbl = list(itertools.combinations_with_replacement(range(P), 2))
    q_dbl = min([chord(K[a] + K[b] - K[c] - K[dd]) for (a, b), (c, dd) in itertools.combinations(dbl, 2)], default=None)
    # sextic: float screen then mp
    kf = np.array(d["k"])
    trip = list(itertools.combinations(range(P), 3))
    s3 = np.array([kf[list(t)].sum() for t in trip]) if trip else np.zeros(0)
    sext = []
    for i in range(len(trip)):
        dd = np.abs((s3[i] - s3[i + 1:] + np.pi) % (2 * np.pi) - np.pi)
        for j in np.where(dd < 1e-2)[0]:
            t1, t2 = trip[i], trip[i + 1 + j]
            if set(t1) & set(t2):
                continue
            q = chord(sum(K[a] for a in t1) - sum(K[a] for a in t2))
            sext.append((float(q), t1, t2))
    sext.sort()
    sext_min_all = None
    if trip:
        allq = []
        for i in range(len(trip)):
            for j in range(i + 1, len(trip)):
                if not set(trip[i]) & set(trip[j]):
                    allq.append(abs((s3[i] - s3[j] + np.pi) % (2 * np.pi) - np.pi))
        sext_min_all = float(min(allq)) if allq else None
    W = np.array(d["weights"])
    orb = W.argmax(1).tolist() if P else []
    av = [abs(x) for x in v]
    seps = sorted(float(chord(K[i] - K[j])) for i, j in pairs)
    rec = dict(name=name, n=n, e=e, beta=beta, F=d["F"], points=P, abs_T00=d["abs_T00"],
               v_min=min(av) if av else None, v_max=max(av) if av else None,
               min_point_separation=seps[0] if seps else None,
               q4_min=quart[0][0] if quart else None,
               q4_min_process=(lab(quart[0][1][0]) + lab(quart[0][1][1]) + "<-" + lab(quart[0][2][0]) + lab(quart[0][2][1])) if quart else None,
               q4_min_with_doubles=float(q_dbl) if q_dbl is not None else None,
               n_quartic_total=len(quart),
               n_quartic_below={str(t): sum(1 for q in quart if q[0] < t) for t in TH},
               q6_min=sext_min_all, n_sextic_below={str(t): sum(1 for q in sext if q[0] < t) for t in TH},
               quartic_smallest=[dict(q=q, out=p1, inn=p2, label=lab(p1[0]) + lab(p1[1]) + "<-" + lab(p2[0]) + lab(p2[1])) for q, p1, p2 in quart[:15]],
               sextic_smallest=[dict(q=q, out=t1, inn=t2) for q, t1, t2 in sext[:10]],
               fermi_orbital=orb, max_weight=[float(W[a].max()) for a in range(P)],
               k=d["k"], v=d["v"], runtime_s=time.time() - t0)
    json.dump(rec, open(HERE / "data" / f"proc_{name}.json", "w"), indent=1)
    return rec


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        f = arg.split(":")
        r = analyse(int(f[0]), int(f[1]), f[2] if len(f) > 2 else "pi/3")
        print(json.dumps({k: r[k] for k in ("name", "F", "v_min", "q4_min", "q4_min_process", "q4_min_with_doubles",
                                            "n_quartic_below", "q6_min", "n_sextic_below", "fermi_orbital", "runtime_s")}), flush=True)
