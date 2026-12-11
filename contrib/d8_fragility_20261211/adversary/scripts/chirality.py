"""Real walk-1/8 members vs one-band proxies: chirality pattern, Q=pi nesting, and the set of exactly resonant
non-forward quartic processes (a,b)->(c,d), k_a+k_b = k_c+k_d mod 2pi (tol 1e-6), classified by chirality."""
import json, sys, os
from itertools import combinations
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "proxy")); sys.path.insert(0, os.path.join(HERE, "..", "..", "rg"))
import pts

def classify(k, v, tol=1e-6):
    P = len(k); ch = ['R' if x > 0 else 'L' for x in v]
    pairs = list(combinations(range(P), 2))
    out = {}
    for i, (a, b) in enumerate(pairs):
        for (c, d) in pairs[i+1:]:
            q = (k[a]+k[b]-k[c]-k[d]) % (2*np.pi)
            if min(q, 2*np.pi-q) < tol:
                t = ''.join(sorted(ch[a]+ch[b])) + '->' + ''.join(sorted(ch[c]+ch[d]))
                t = {'LL->RR': 'RR<->LL', 'LL->LL': 'LL<->LL', 'RR->RR': 'RR<->RR'}.get(t, t)
                if t == 'RR->LL': t = 'RR<->LL'
                if t in ('LR->LL', 'LR->RR', 'LL->LR', 'RR->LR'): t = 'RL<->RR/LL'
                out[t] = out.get(t, 0) + 1
    nest = all(any(abs(np.angle(np.exp(1j*(k[j]-k[i]-np.pi)))) < tol and v[i]*v[j] < 0 for j in range(P)) for i in range(P))
    return ''.join('R' if x > 0 else 'L' for x in v), nest, out

for F, real in ((3, "fermi_wall3.json"), (4, "fermi_wall6.json")):
    d = json.load(open(os.path.join(HERE, "..", "..", "rg", real)))
    print("REAL ", real, *classify(np.array(d['k']), np.array(d['v']), tol=1e-7))
    tt, p, nu, v = pts.info(F, "base")
    print("PROXY F=%d" % F, *classify(np.array(p), np.array(v)))

# pi-nesting mismatches of the real members at 60 digits (k_R - pi vs nearest L point; relative |v| difference)
import mpmath as mp
mp.mp.dps = 60
for f in ['fermi_wall2.json', 'fermi_wall3.json', 'fermi_model_wall_n4.json', 'fermi_model_wall_n5.json',
          'fermi_wall6.json', 'fermi_wall10.json']:
    d = json.load(open(os.path.join(HERE, "..", "..", "rg", f)))
    ks = [mp.mpf(s) for s in d['k_str']] if 'k_str' in d else [mp.mpf(x) for x in d['k']]
    v = d['v']; P = len(ks); out = []
    for i in [i for i in range(P) if v[i] > 0]:
        j = min(range(P), key=lambda j: abs(mp.sin((ks[j]-(ks[i]-mp.pi))/2)))
        out.append((round(float(ks[i]), 4), '%.1e' % float(abs(mp.sin((ks[j]-(ks[i]-mp.pi))/2))*2), v[j] < 0,
                    '%.1e' % (abs(v[i]+v[j])/abs(v[i]))))
    print("nesting", f, out)
