"""[heuristic RG] One-loop g_c(q) for the toy via fragility.py: for each phi (mismatch q) and sign of V, the largest
|V| with no dimensionless vertex reaching 1 (flow to l=60, near-resonant vertices off at l_q = ln(Lambda/q)).
Also l*(V) at q = 0 and the implied xi_0 = e^{l*}/Lambda. Writes data/oneloop.json."""
import json, sys, numpy as np
from oneloop import fermiset, vertex, lstar
from band import fermi, mismatch

out = dict(nu=0.25, scan=[], q0=[])
for Lam in [None, 0.1] if len(sys.argv) < 2 else [None]:
    fs, ks, v = fermiset(0.0, 0.25, Lambda=Lam)
    G = vertex(fs, 1.0)
    for V in list(np.round(np.arange(-2.4, 0.0, 0.1), 3)) + list(np.round(np.arange(0.5, 4.41, 0.5), 3)):
        l = lstar(fs, V * G, lmax=40)
        out["q0"].append(dict(Lambda=fs.Lambda, V=float(V), lstar=float(l), xi0=float(np.exp(l) / fs.Lambda)))
    for phi in [0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.125, 0.15, 0.2]:
        fs, ks, v = fermiset(phi, 0.25, Lambda=Lam)
        G = vertex(fs, 1.0)
        row = dict(Lambda=fs.Lambda, phi=phi, q=abs(mismatch(ks)), k=ks.tolist(), v=v.tolist())
        for sgn in ((+1, -1) if phi in (0.01, 0.05) else (-1,)):
            row["Vc_%s" % ("pos" if sgn > 0 else "neg")] = float(sgn * fs.critical_scale(sgn * G, 60.0, lo=1e-3, hi=20, iters=14))
        # forward-only threshold (dimensionless forward vertex = 1)
        row["V_fwd_threshold"] = float(1 / np.abs(fs.dimless(G) * fs.mask_at(100)).max())
        out["scan"].append(row)
        print(row["Lambda"], phi, round(row["q"], 4), row.get("Vc_pos"), row["Vc_neg"], row["V_fwd_threshold"], flush=True)
json.dump(out, open("data/oneloop.json", "w"), indent=1)
