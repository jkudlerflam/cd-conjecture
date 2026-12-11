"""Independent exhaustive enumerator: all l, all nonempty D subset [0,l) (0 not required), all constants c (no flip
reduction), all windows s <= min D, e = s + r >= l + max D + 1, all alphabets A (size d) on D.
Reports per mode: frames, frames with some A passing the monotone pair conditions, full hits."""
import sys, itertools, time, json
from mychk import gate_set, conditions
d, r = int(sys.argv[1]), int(sys.argv[2])
mmin = max(1, (d - 1).bit_length())
t0 = time.time(); nfr = 0; out = {'sp': [0, 0, []], 'nsp': [0, 0, []]}
for l in range(1, r + 1):
    for m in range(mmin, l + 1):
        for D in itertools.combinations(range(l), m):
            if l + max(D) + 1 - min(D) > r: continue
            nonD = [q for q in range(l) if q not in D]
            for c in itertools.product((0, 1), repeat=len(nonD)):
                cst = dict(zip(nonD, c))
                for s in range(l + max(D) + 1 - r, min(D) + 1):
                    nfr += 1; e = s + r
                    pairok = {'sp': False, 'nsp': False}; hit = {'sp': False, 'nsp': False}
                    for A in itertools.combinations(range(2 ** m), d):
                        if hit['sp'] and hit['nsp']: break
                        T = gate_set(l, list(D), cst, A, s, e)
                        res = conditions(l, list(D), r, s, T, want=())
                        for mode, sp in (('sp', True), ('nsp', False)):
                            if res['EXCL'] and res['FIELD'] and (res['SPACING'] or not sp):
                                pairok[mode] = True
                        if pairok['nsp'] and not hit['nsp']:
                            full = conditions(l, list(D), r, s, T)
                            for mode, sp in (('sp', True), ('nsp', False)):
                                if full['ok'] if sp else (full['CONS'] and full['EXCL'] and full['FIELD']):
                                    if not hit[mode]:
                                        hit[mode] = True
                                        ws = [''.join(str((a >> (m-1-D.index(q))) & 1) if q in D else str(cst[q]) for q in range(l)) for a in A]
                                        out[mode][2].append((l, D, c, s, e, ws))
                    for mode in ('sp', 'nsp'):
                        out[mode][0] += pairok[mode]; out[mode][1] += hit[mode]
print(json.dumps(dict(d=d, r=r, frames=nfr, sec=round(time.time()-t0),
      spacing=dict(pair_ok_frames=out['sp'][0], hit_frames=out['sp'][1], ex=out['sp'][2][:3]),
      nospacing=dict(pair_ok_frames=out['nsp'][0], hit_frames=out['nsp'][1], ex=out['nsp'][2][:3]))))
