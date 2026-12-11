"""Table of dilute-limit label couplings (a_like, and the two eigen-lengths [a_e, a_o] of the unlike length matrix) for the ladder models vs m and knobs.
usage: python3 twobody_table.py m 'json list of knob dicts (units of t)' [Lfac]"""
import sys, json, numpy as np
from twobody import TwoBody
from labelchain import couplings
from lad import params
m = int(sys.argv[1]); knobs = json.loads(sys.argv[2]); Lf = int(sys.argv[3]) if len(sys.argv) > 3 else 300
for kn in knobs:
    t = params(m, kn.get('kappa'))['t']
    kw = {k: (v * t if k in ('tau', 'W', 'Vp', 'Vm', 'X', 'lam_like', 'lam_un') else v) for k, v in kn.items()}
    tb = TwoBody(m, **kw)
    try:
        A, G, info = couplings(tb, m * Lf)
    except Exception as e:
        print(json.dumps(kn), 'two-body BOUND state or fit failure (%s)' % type(e).__name__, flush=True); continue
    ev = {}
    for d in range(1, m // 2 + 1):
        ev[d] = np.linalg.eigvalsh(np.array([[A[d], G[d]], [G[d], A[(-d) % m]]]))
    s = ' '.join('d%d:[%.2f,%.2f]' % (d, *ev[d]) for d in ev)
    err = max(v['err'] for v in info.values())
    mixed = all(A[0] > ev[d][0] for d in ev)
    print(json.dumps(kn), 'a_like %.2f' % A[0], s, 'fiterr %.0e' % err, 'MIX' if mixed else 'demix', flush=True)
