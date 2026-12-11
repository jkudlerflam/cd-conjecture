"""Check an optimizer bond at L = 6, 8, 10 (L=10: momenta n = 0, +-1, 5 only).  python check10.py FILE TAG"""
import sys, json
from clib import *
f, tag = sys.argv[1], sys.argv[2]
row = [json.loads(l) for l in open(f) if json.loads(l)['tag'] == tag][0]
h = np.array(row['h'], complex)
res = analyse(h, [6, 8], nev=2, log=True)
r10 = analyse(h, [10], nev=2, ks=[0, 1, -1, 5], log=True)
res[10] = r10[10]
cv = 6 * (res[8]['e0'] - res[10]['e0']) / (np.pi * (1 / 100 - 1 / 64)); res[10]['c_cas'] = cv / res[10]['v']
s = summary(res); print(tag, s, res[10]['x'], res[10]['xk'])
json.dump(dict(tag=tag, src=f, summary=s, res={str(k): v for k, v in res.items()}), open(f'data/check10_{tag.replace(":", "_")}.json', 'w'), default=float, indent=1)
