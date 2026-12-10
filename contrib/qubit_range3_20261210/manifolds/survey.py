"""Sector counts at orders 1,2 (and 3 at small L) for every exponential face representative."""
import json
from sectors import REPS
from orders import run
res = {}
for name, face in REPS.items():
    res[name] = {}
    for cls in ['gen', 'X', 'U1']:
        for n, Ls in [(1, [10, 12, 14, 16]), (2, [10, 12, 14]), (3, [10, 12])]:
            row = {}
            for L in Ls:
                nG, nC, fr = run(face, cls, n, L)
                row[L] = (nG, nC, len(fr))
            res[name]['%s%d' % (cls, n)] = row
            print(name, cls, n, row, flush=True)
            if all(v[1] <= L + 1 for L, v in row.items()):
                break   # sector count already O(L): stop raising the order
json.dump(res, open('survey.json', 'w'), indent=1)
