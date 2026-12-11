"""c from entanglement growth at fixed density and fixed l/L between two sizes: c = 3 [S_2 - S_1] / ln(L_2/L_1)."""
import json, os, numpy as np
D = os.environ.get('LFD_OUT', 'data')
def S(L, c):
    f = os.path.join(D, 'ent_m3_L%d_%s.json' % (L, c))
    if os.path.exists(f):
        return {int(k): v['S'] for k, v in json.load(open(f))['S'].items()}
    out = {}
    for line in open(os.path.join(D, 'ent_m3_L%d_%s_partial.txt' % (L, c))):
        l, s = line.split()[:2]; out[int(l)] = float(s)
    return out
for tag, (L1, c1), (L2, c2) in [('rho=1/6 mixed', (24, '022'), (36, '033')), ('rho=1/6 single', (24, '004'), (36, '006')),
                                ('rho=1/9 mixed', (36, '022'), (54, '033')), ('rho=1/9 single', (36, '004'), (54, '006'))]:
    s1, s2 = S(L1, c1), S(L2, c2)
    res = []
    for frac in (1 / 6, 1 / 4, 1 / 3, 1 / 2):
        l1, l2 = round(L1 * frac), round(L2 * frac)
        if l1 in s1 and l2 in s2 and l1 % 3 == 0 and l2 % 3 == 0:
            res.append('l/L=%.3f: c=%.2f' % (frac, 3 * (s2[l2] - s1[l1]) / np.log(L2 / L1)))
    print(tag, '|', '; '.join(res))
