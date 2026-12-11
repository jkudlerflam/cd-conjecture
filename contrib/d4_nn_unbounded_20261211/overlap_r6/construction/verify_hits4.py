"""verify_hits4.py — run verify4 (triple-level BFS, OBC + PBC) on every pair-level hit in data_search4_*.json.
Tests every 4-subset of the hit's label set S (not only S itself).  Writes verify_hits4.json."""
import json, glob, itertools, sys
import numpy as np
from verify4 import verify

def w4(x): return np.base_repr(x, 4).zfill(4)

def main(files, Ls):
    res = []
    for f in sorted(files):
        for h in json.load(open(f))['hits']:
            S = [w4(x) for x in h['S'] if x]
            rep = h['rep']; cl = {}
            for p, r in enumerate(rep): cl.setdefault(r, []).append(np.base_repr(p, 4).zfill(2))
            best = None
            for sub in itertools.combinations(S, 4):
                out = verify(rep, list(sub), Ls, cap=3_000_000)
                bad = [o for o in out if o.get('merged') or o.get('not_passing') or o.get('error')]
                if not bad:
                    best = sub; break
                if best is None:
                    first = bad[0]
            r = {'file': f, 'classes': [v for v in cl.values() if len(v) > 1], 'S': S,
                 'surviving_4subset': best,
                 'example_failure': None if best else {k: (str(v) if k in ('merged', 'not_passing') else v)
                                                       for k, v in first.items()}}
            print(json.dumps(r), flush=True); res.append(r)
    return res

if __name__ == '__main__':
    Ls = [int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else [12]
    res = main(glob.glob(sys.argv[1]), Ls)
    json.dump(res, open(sys.argv[3] if len(sys.argv) > 3 else 'verify_hits4.json', 'w'), indent=0)
