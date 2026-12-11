"""Larger-size ED for one point: E0 and low levels in all momenta at each L, entanglement on the largest ring.
python confirm.py FAMILY 'k=v,k=v' --Ls 8,10,12 --entL 12 --out data/confirm.jsonl [--nev 2]
Prints Casimir c for all size pairs (velocity from the larger size) and ring-entanglement c (l>=1 and l>=2 fits)."""
import json, argparse, time
import numpy as np
from core import low_spectrum, summarize, casimir_c, ent_c
from families import FAMILIES
ap = argparse.ArgumentParser()
ap.add_argument('family'); ap.add_argument('params'); ap.add_argument('--Ls', default='8,10,12'); ap.add_argument('--entL', type=int, default=0)
ap.add_argument('--out', default='data/confirm.jsonl'); ap.add_argument('--nev', type=int, default=2); ap.add_argument('--tag', default='')
ap.add_argument('--ks', default='', help='L:n1;n2|L:... restrict momenta at size L (reflection-symmetric bonds: n and L-n equal)')
a = ap.parse_args()
kw = {kv.split('=')[0]: float(kv.split('=')[1]) for kv in a.params.split(',')}
h, ch = FAMILIES[a.family](**kw)
Ls = [int(x) for x in a.Ls.split(',')]
S = {}; ent = None; spec = {}
KS = {int(x.split(':')[0]): [int(y) for y in x.split(':')[1].split(';')] for x in a.ks.split('|') if x}
for L in Ls:
    t = time.time()
    if L == a.entL:
        sp, best = low_spectrum(h, L, a.nev, ch, want_vec=True, ks=KS.get(L))
        ells = np.arange(1, L // 2 + 1)
        c1, c2, Sl = ent_c(best[2], L)
        c3, _, _ = ent_c(best[2], L, lmin=2)
        ent = dict(L=L, c_l1=c1, c_alt=c2, c_l2=c3, S=Sl, k0=best[1])
    else:
        sp = low_spectrum(h, L, a.nev, ch, ks=KS.get(L))
    spec[L] = sp
    S[L] = summarize(sp, L)
    print(f'L={L} {time.time()-t:.0f}s', {k: S[L][k] for k in ('E0', 'k0', 'gsk', 'deg', 'v', 'Lgap')}, flush=True)
cas = {}
for i, a1 in enumerate(Ls):
    for b in Ls[i + 1:]:
        cas[f'{a1}_{b}'] = float(casimir_c(S[a1], S[b], S[b]['v']))
print('casimir', {k: round(v, 3) for k, v in cas.items()})
if ent:
    print('ent', {k: (round(v, 3) if isinstance(v, float) else v) for k, v in ent.items() if k != 'S'}, np.round(ent['S'], 4))
with open(a.out, 'a') as f:
    f.write(json.dumps(dict(family=a.family, params=kw, tag=a.tag, sizes=S, casimir=cas, ent=ent,
                            spec={str(L): sorted(spec[L])[:12] for L in Ls}), default=float) + '\n')
