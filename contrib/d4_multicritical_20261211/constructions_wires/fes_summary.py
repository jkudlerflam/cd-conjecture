"""Summarise data/fes_*.json: per chi S, xi; c from consecutive slopes of S vs ln xi, and c_chi from
dS/dln chi = 1/(sqrt(12/c)+1) (Pollmann et al. kappa formula)."""
import json, glob, sys, numpy as np
for f in sorted(glob.glob(sys.argv[1] if len(sys.argv) > 1 else 'data/fes_*.json')):
    try:
        r = json.loads(open(f).read().strip().split('\n')[-1])
    except Exception:
        continue
    rows = r['rows']
    chi = np.array([x['chi'] for x in rows]); S = np.array([x['Smean'] for x in rows]); xi = np.array([x['xi'] for x in rows])
    cx = 6 * np.diff(S) / np.diff(np.log(xi))
    s = np.diff(S) / np.diff(np.log(chi)); cc = 12 / (1 / s - 1) ** 2
    print(f, 'chi', chi.tolist(), 'c(S~ln xi)', np.round(cx, 2).tolist(), 'c(S~ln chi)', np.round(cc, 2).tolist())
