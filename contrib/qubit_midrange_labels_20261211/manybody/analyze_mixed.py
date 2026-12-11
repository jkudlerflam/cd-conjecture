"""Summarize mixed_*.json: ground sector, composition gap (to the best other composition and
to the best composition with a third residue), K=pi partner, lowest K=1 level, all x L."""
import json, glob, sys
import numpy as np

def summ(fn):
    d = json.load(open(fn)); L, P, t = d['L'], d['P'], d['t']; rows = []
    for J, ev in d['spectra'].items():
        lv = {s: v for s, v in ev.items()}
        gs = min(lv, key=lambda s: lv[s][0]); c0, k0 = gs.split('_'); E0 = lv[gs][0]
        comp = lambda s: s.split('_')[0]; kk = lambda s: int(s.split('_')[1])
        occ0 = sum(1 for ch in c0 if ch != '0')
        same = {kk(s): v for s, v in lv.items() if comp(s) == c0}
        other = min(v[0] for s, v in lv.items() if comp(s) != c0)
        third = [v[0] for s, v in lv.items() if sum(1 for ch in comp(s) if ch != '0') > occ0]
        def nb(s):  # compositions differing by moving one particle between the two occupied residues
            a = np.array([int(ch) for ch in comp(s)]); b = np.array([int(ch) for ch in c0])
            return sum(abs(a - b)) == 2 and sum(1 for ch in comp(s) if ch != '0') == occ0
        flip = [v[0] for s, v in lv.items() if nb(s)]
        e_all0 = sorted(same.get(0, [np.inf]))
        r = dict(J=float(J), gs=gs, E0=E0 / t, e_per_N=E0 / t / d['N'],
                 Lgap_comp=L * (other - E0) / t,
                 Lgap_flip=L * (min(flip) - E0) / t if flip else None,
                 Lgap_third=L * (min(third) - E0) / t if third else None,
                 Lgap_Kpi=L * (same[P // 2][0] - E0) / t if P // 2 in same else None,
                 Lgap_K1=L * (same[1][0] - E0) / t if 1 in same else None,
                 Lgap_K0_2=L * (e_all0[1] - E0) / t if len(e_all0) > 1 else None)
        rows.append(r)
    return d, rows

if __name__ == '__main__':
    for fn in sorted(glob.glob(sys.argv[1] if len(sys.argv) > 1 else 'mixed_*.json')):
        d, rows = summ(fn); print(fn, 'N', d['N'])
        for r in rows:
            print('  ' + ' '.join(f'{k}={v:.3f}' if isinstance(v, float) else f'{k}={v}' for k, v in r.items()))
