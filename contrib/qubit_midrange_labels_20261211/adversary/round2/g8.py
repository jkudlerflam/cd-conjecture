"""q=3 with G8 kept (V8=+8, i.e. only range<=8 contact jets V5,V7): does the all-residue winner survive?"""
import sys, numpy as np, json
from med import build, low, comps, canon
L = int(sys.argv[1]); N = L // 6; t = 128 / 3
out = {}
for J in (0.1, 0.25):
    res = {}
    for c in sorted(set(canon(c) for c in comps(N, 3))):
        res[''.join(map(str, c))] = min(low(build(3, L, c, k, J=J, Js=J, dV={8: 8 / t}), 1)[0] / t for k in range(L // 6 + 1))
    o = sorted(res, key=res.get); out[J] = [(c, res[c]) for c in o]
    print(L, J, ' | '.join(f'{c}:{res[c]:.4f}' for c in o), flush=True)
json.dump(out, open(f'g8_q3_L{L}.json', 'w'))
