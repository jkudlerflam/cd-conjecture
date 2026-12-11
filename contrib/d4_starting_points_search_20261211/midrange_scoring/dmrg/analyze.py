"""Summarise data/q*_L*_J*.json: energies per composition, chi convergence, gaps, S_mid, c_mid between sizes."""
import json, glob, re, math, sys
import numpy as np
rows = {}
for f in sorted([f for f in glob.glob('data/q*_L*_J*.json') if 'chi' not in f]):
    q, L, J = re.match(r'data/q(\d)_L(\d+)_J([\d.]+)\.json', f).groups()
    for r in json.load(open(f)):
        key = (int(q), float(J), int(L), ''.join(map(str, r['compo'])))
        h = r['hist']
        S = r['S']; smid = S[len(S) // 2] if len(S) % 2 else S[len(S) // 2 - 1]
        E2 = h[-1]['E_t']; Eext = E2
        if len(h) > 1 and h[-2]['terr'] > h[-1]['terr'] > 1e-12:
            Eext = E2 + (E2 - h[-2]['E_t']) * h[-1]['terr'] / (h[-2]['terr'] - h[-1]['terr'])
        rows[key] = dict(E=Eext, Eraw=E2, dE=(h[-1]['E_t'] - h[-2]['E_t']) if len(h) > 1 else float('nan'),
                         chi=h[-1]['maxchi'], Smid=smid, Smax=max(S), N=sum(r['compo']), Rcorr=r.get('Rcorr'))
out = []
def p(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
p('E/t = truncation-extrapolated (linear in max truncation error between the last two chi); E_raw = last chi.')
p('| q | J | L | N | composition | E/t (extrap.) | E_raw/t | E(chi_max)-E(chi_prev) | chi | S_mid | E-E(balanced) | (E-E_bal)*L |')
p('|---|---|---|---|---|---|---|---|---|---|---|---|')
for q in (1, 3):
    for J in sorted({k[1] for k in rows if k[0] == q}):
        for L in sorted({k[2] for k in rows if k[0] == q and k[1] == J}):
            ks = sorted([k for k in rows if k[:3] == (q, J, L)], key=lambda k: rows[k]['E'])
            m = 4 if q == 1 else 3
            bal = [k for k in ks if len(set(k[3])) == 1 and k[3][0] != '0'] or [k for k in ks if '0' not in k[3]]
            Eb = rows[bal[0]]['E'] if bal else float('nan')
            for k in ks:
                r = rows[k]
                p(f'| {q} | {J} | {L} | {r["N"]} | {k[3]} | {r["E"]:.6f} | {r["Eraw"]:.6f} | {r["dE"]:.1e} | {r["chi"]} | {r["Smid"]:.3f} | '
                  f'{r["E"] - Eb:+.5f} | {(r["E"] - Eb) * L:+.3f} |')
p('')
p('c_mid = 6 [S_mid(L2) - S_mid(L1)] / ln(L2/L1), same composition type (balanced / two-residue / single)')
def ctype(c):
    nz = [x for x in c if x != '0']
    return {1: 'single', 2: 'two'}.get(len(nz), 'all' if len(nz) == len(c) and len(set(nz)) == 1 else None)
for q in (1, 3):
    for J in sorted({k[1] for k in rows if k[0] == q}):
        for typ in ('all', 'two', 'single'):
            pts = sorted((k[2], rows[k]['Smid'], k[3]) for k in rows if k[:2] == (q, J) and ctype(k[3]) == typ)
            if typ == 'two':   # keep balanced two-residue only
                pts = [x for x in pts if len(set(ch for ch in x[2] if ch != '0')) == 1]
            for (L1, S1, c1), (L2, S2, c2) in zip(pts, pts[1:]):
                p(f'q={q} J={J} {typ}: L {L1}->{L2} ({c1}->{c2}) S {S1:.3f}->{S2:.3f}  c_mid={6 * (S2 - S1) / math.log(L2 / L1):.2f}')
open('results_table.md', 'w').write('\n'.join(out) + '\n')
