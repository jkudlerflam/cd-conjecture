"""Table of dilute-limit label couplings (A(0)=a_like, a_e(d)=A+G, a_o(d)=A-G) for the ladder models vs m and knobs.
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
    A, G, info = couplings(tb, m * Lf)
    s = ' '.join('d%d:[%.2f,%.2f]' % (d, A[d] + G[d], A[d] - G[d]) for d in range(1, m // 2 + 1))
    err = max(v['err'] for v in info.values())
    mixed = all(A[0] > A[d] + G[d] for d in range(1, m))
    print(json.dumps(kn), 'a_like %.2f' % A[0], s, 'fiterr %.0e' % err, 'MIX' if mixed else 'demix', flush=True)
