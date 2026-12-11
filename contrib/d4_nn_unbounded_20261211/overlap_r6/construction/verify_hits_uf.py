"""verify_hits_uf.py — triple-level exact Krylov verdict for every pair-level hit of data_search*.json files.
For each hit: union-find classes on all 4^L states (OBC and PBC, each L in Ls), then for every 4-subset of the
hit's label set: all multisets of <= 3 labels, every ordering (seed = concatenation + 0 padding).  A 4-subset
survives iff no two contents share a component and every content's orderings share one (passing), for all L, bc.
Also prints the abelian rank of the label content vectors (vacuum quotiented; verify_uf.abelian_rank).
Usage: python verify_hits_uf.py '<glob>' <wordlen> <L1,L2,..> <out.json>"""
import sys, glob, json, itertools
import numpy as np
from verify_uf import classes_bc, abelian_rank


def check_subset(Rs, S):
    for (L, pbc), R in Rs.items():
        content_of = {}; comps_of = {}
        for k in range(4):
            for ms in itertools.combinations_with_replacement(range(len(S)), k):
                if sum(len(S[i]) for i in ms) > L:
                    continue
                for order in set(itertools.permutations(ms)):
                    w = ''.join(S[i] for i in order)
                    c = int(R[int(w + '0' * (L - len(w)), 4)])
                    content_of.setdefault(c, set()).add(ms); comps_of.setdefault(ms, set()).add(c)
        merged = [sorted(v) for v in content_of.values() if len(v) > 1]
        notpass = [m for m, v in comps_of.items() if len(v) > 1]
        if merged or notpass:
            return {'L': L, 'pbc': pbc, 'merged': [[[S[i] for i in m] for m in g] for g in merged[:2]],
                    'not_passing': [[S[i] for i in m] for m in notpass[:2]]}
    return None


if __name__ == '__main__':
    pat, wl, Ls, outf = sys.argv[1], int(sys.argv[2]), [int(x) for x in sys.argv[3].split(',')], sys.argv[4]
    res = []
    for f in sorted(glob.glob(pat)):
        for h in json.load(open(f))['hits']:
            rep = np.array(h['rep'], np.int64)
            S = [np.base_repr(x, 4).zfill(wl) for x in h['S'] if x]
            cl = {}
            for p, r in enumerate(h['rep']): cl.setdefault(r, []).append(np.base_repr(p, 4).zfill(2))
            Rs = {(L, pbc): classes_bc(rep, L, pbc) for L in Ls for pbc in (False, True)}
            surv = None; fails = []
            for sub in itertools.combinations(S, 4):
                bad = check_subset(Rs, list(sub))
                if bad is None:
                    surv = list(sub); break
                fails.append({'S': list(sub), 'abelian_rank': abelian_rank(h['rep'], sub), **bad})
            r = {'file': f, 'classes': [v for v in cl.values() if len(v) > 1], 'S': S, 'surviving_4subset': surv,
                 'failures': fails}
            print(json.dumps(r)[:600], flush=True); res.append(r)
            del Rs
    json.dump(res, open(outf, 'w'), indent=1)
    print('hits', len(res), 'surviving', sum(1 for r in res if r['surviving_4subset']))
