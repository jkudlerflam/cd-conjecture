"""[numerical] check of the order-4 two-body penalty formula on P2 (gaps>=3):
   Pi3 = (2/3)|p - (al^2 - al*be + be^2)|^2 (gap 3),  Pi4 = |p - (al^2+be^2)/2|^2 (gap 4),
   Pi2 = |al-be|^2/2 (order-2 gap-2 penalty),
where al, be are the order-1 creation amplitudes (al n_j b+_{j+1} + be b+_j n_{j+1}), p the order-2 pair
amplitude; all other nearest-neighbour jets at orders 1-3 random (v1; v2,a2,b2; v3,p3,a3,b3), one-body
counterterms (u,t,f,s) refitted at orders 2,3,4. Also checks: no other two-particle order-4 elements, and
pair additivity on three-particle states."""
import numpy as np, json, sys
from tools import *
rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
L = int(sys.argv[1]) if len(sys.argv) > 1 else 12
c = lambda s=1.: s*(rng.normal() + 1j*rng.normal())
out = []
for trial in range(6):
    al = 1 + c(0.15); be = -1 + c(0.15); p = c(1.5)
    ex = {1: dict(a=al-1, b=be+1, v=rng.normal()),
          2: dict(p=p - 1, v=rng.normal(), a=c(0.3), b=c(0.3)),   # base q=1 has p=1
          3: dict(v=rng.normal(), p=c(0.3), a=c(0.3), b=c(0.3))}
    J, o, rep = run(L, 1, ex, order=4, P4_override=None)
    P2 = o['P2']; idx = words_index(P2); K4 = dense(o['K'][4]); S2 = dense(o['S'][2]); Pw = o['P']; ip = words_index(Pw)
    pi = {}
    for g in (3, 4, 5, 6):
        i = idx[two_particle(L, 0, g)]
        pi[g] = K4[i, i].real
        off = np.abs(np.delete(K4[i], i)).max()
        pi['off%d' % g] = off
    pi2 = S2[ip[two_particle(L, 0, 2)], ip[two_particle(L, 0, 2)]].real
    pred3 = 2/3*abs(p - (al**2 - al*be + be**2))**2; pred4 = abs(p - (al**2 + be**2)/2)**2; pred2 = abs(al-be)**2/2
    # three-particle additivity
    add = []
    for gs in ((3, 3), (3, 4), (4, 4), (4, 3), (3, 5), (4, 5)):
        if sum(gs) + 3 > L: continue
        w = (1 | 1 << gs[0] | 1 << (gs[0]+gs[1]))
        i = idx[w]; gw = L - sum(gs); pw = pi[gw] if gw in pi else (pi[3] if gw == 3 else 0.)
        add.append(abs(K4[i, i].real - pi[gs[0]] - pi[gs[1]] - (pi.get(gw, 0.) if gw < 7 else 0.)))
    r = dict(al=str(al), be=str(be), p=str(p), Pi2=pi2, pred2=pred2, Pi3=pi[3], pred3=pred3, Pi4=pi[4], pred4=pred4,
             Pi5=pi[5], Pi6=pi[6], maxoff=max(pi['off3'], pi['off4'], pi['off5'], pi['off6']),
             three_body_nonadditivity=max(add), K3_manybody=rep['K3_manybody'], S1=rep['S1'])
    out.append(r)
    print({k: (round(v, 10) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
json.dump(out, open('check_penalty_L%d.json' % L, 'w'), indent=1)
