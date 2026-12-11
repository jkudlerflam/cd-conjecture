"""Task 3: m = 4, L = 24 ground energies per label content (sG = +1, open, chi = 200)."""
import json, os
from collections import defaultdict
H = os.path.dirname(os.path.abspath(__file__))
T = defaultdict(dict)
for l in open(os.path.join(H, 'data', 'runs.jsonl')):
    r = json.loads(l)
    if r['m'] == 4 and r['L'] == 24 and r['chi'] == 200 and len(r['content']) == 4:
        T[r['x']][''.join('%d.' % c for c in r['content'])[:-1]] = (r['E'], r['trunc'])
for x in sorted(T):
    d = T[x]; e0 = d.get('6.6.6.6', (float('nan'),))[0]
    print('x=%5.2f ' % x + '  '.join('%s: %+.4f' % (k, v[0] - e0) for k, v in sorted(d.items(), key=lambda kv: kv[1][0])),
          ' (E - E[6666]; maxtrunc %.0e)' % max(v[1] for v in d.values()))
