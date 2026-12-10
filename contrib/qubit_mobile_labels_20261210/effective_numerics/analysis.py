"""Regenerates every table quoted in NUMERICS.md from data/*.json. Output: results.txt"""
import json, glob, numpy as np
out = []
P = lambda *a: out.append(' '.join(str(x) for x in a))
ld = lambda f: json.load(open('data/' + f))

P('== T1. J=0 ferro threshold: charge magnon and single-minority cost ==')
d = ld('m4_nu8_lam1_kap1.json')['data']
for L in (16, 24, 32, 40, 48):
    rows = [x for x in d if x['L'] == L and x['J'] == 0.0]
    E0 = min(e for x in rows for e in x['E'])
    c0 = tuple(x['comp'] for x in rows if abs(x['E'][0] - E0) < 1e-9)[0]
    mag = sorted(e for x in rows if x['comp'] == c0 for e in x['E'])[1] - E0
    imp = min(x['E'][0] for x in rows if x['comp'] != c0) - E0
    P(f' m=4 L={L}: magnon {mag:.4f} (L^2*={mag*L*L:.0f})  minority {imp:.4f} (L*={imp*L:.1f})')
d = ld('m3_nu6_lam1_kap1.json')['data']; t = 128 / 3
for L in (18, 24, 30, 36, 42, 48):
    rows = [x for x in d if x['L'] == L and x['J'] == 0.0]
    E0 = min(e for x in rows for e in x['E'])
    c0 = [x['comp'] for x in rows if abs(x['E'][0] - E0) < 1e-9][0]
    mag = sorted(e for x in rows if x['comp'] == c0 for e in x['E'])[1] - E0
    imp = min(x['E'][0] for x in rows if x['comp'] != c0) - E0
    P(f' m=3 L={L}: magnon/t {mag/t:.4f} (L^2*={mag/t*L*L:.0f})  minority/t {imp/t:.4f} (L*={imp/t*L:.1f})')

P('\n== T2. Impurity: E(J=0)*L and exchange gain E(0)-E(J), m=4 nu=1/8, kap=1 ==')
d = ld('imp_m4_nu8.json')['data']
for L in sorted(set(x['L'] for x in d)):
    for dr in (1, 2):
        rs = [x for x in d if x['L'] == L and x['dr'] == dr]; E0 = [x['E'] for x in rs if x['J'] == 0][0]
        P(f' L={L} dr={dr} E0*L={E0*L:.1f} gain', ' '.join(f"J={x['J']}:{E0-x['E']:.4f}" for x in rs if x['J'] > 0))

P('\n== T3. Threshold J_c(L) (units of t) ==')
for f in ('jc_m4_nu8_kap1.json', 'jc_m4_nu8_kap0.json', 'jc_m3_nu6_kap1.json'):
    r = ld(f)['res']
    P(' ', f, ' '.join(f"L={x['L']}:{x['Jc']:.3f}{tuple(x['comp_at_Jc'])}" for x in r))

P('\n== T4. Ground composition and lowest other-composition gaps, m=4 nu=1/8 kap=1 ==')
d = ld('m4_nu8_lam1_kap1.json')['data'] + ld('m4_nu8_L56_sel.json')['data'] + ld('m4_nu8_L56_sel_negJ.json')['data']
def table(d, J, Ls):
    for L in Ls:
        rows = [x for x in d if x['L'] == L and x['J'] == J]
        if not rows: continue
        byc = {}
        for x in rows:
            for e in x['E']: byc.setdefault(tuple(x['comp']), []).append((e, x['k']))
        mins = sorted((min(v)[0], c, min(v)[1]) for c, v in byc.items()); E0, c0, k0 = mins[0]
        if len(mins) < 2: mins.append((np.nan, None, None))
        Pk = L // len(c0)
        lev = {}
        for x in rows:
            if tuple(x['comp']) == c0:
                lev.setdefault(min(x['k'], (Pk - x['k']) % Pk), []).extend(x['E'])
        dk1 = min(lev.get(1, [np.nan])) - E0; dpi = min(lev.get(Pk // 2, [np.nan])) - E0
        P(f'  J={J} L={L} GS {c0} k={k0} E0={E0:.4f} | next comp {mins[1][1]} +{mins[1][0]-E0:.3f} (L*={L*(mins[1][0]-E0):.1f})'
          f' | in-comp k=1: {dk1:.3f} (L*={L*dk1:.0f}) k=pi: {dpi:.3f} (L*={L*dpi:.1f})')
for J in (-4.0, 2.0, 3.0, 4.0, 6.0, 10.0):
    table(d, J, (16, 24, 32, 40, 48, 56))
P(' (L=56 used only compositions within sum|N_a-N/m|<=4 of balanced)')

P('\n== T5. J <-> -J: equal spectra when every present species has N-N_a even; otherwise label twist energy ==')
def Emin(L, J, c):
    xs = [e for x in d if x['L'] == L and x['J'] == J and tuple(x['comp']) == c for e in x['E']]
    return min(xs) if xs else None
for J in (4.0, 6.0):
    for L, c in ((24, (0, 1, 1, 1)), (32, (1, 1, 1, 1)), (40, (1, 1, 1, 2)), (40, (0, 1, 3, 1)), (48, (1, 1, 2, 2)), (48, (0, 2, 2, 2)), (56, (1, 2, 2, 2))):
        a, b = Emin(L, J, c), Emin(L, -J, c)
        if a is None or b is None: continue
        N = L // 8
        P(f'  J={J} L={L} {c} N-N_a odd: {[(N-n)%2 for n in c if n]} E(+J)={a:.4f} E(-J)={b:.4f} diff={b-a:.4f}')

P('\n== T6. label-diagonal potentials scaled by kap (J=6, m=4) ==')
for k in (0, 2):
    dd = ld(f'm4_nu8_sel_kap{k}.json')['data']; P(' kap', k)
    table(dd, 6.0, (32, 40, 48, 56))

P('\n== T7. m=3 nu=1/6 (J in units of t) ==')
d3 = ld('m3_nu6_lam1_kap1.json')['data']
for Jt in (-3, 1, 2, 3, 5):
    table(d3, Jt * t, (18, 24, 30, 36, 42, 48))

P('\n== T8. tau T1 comparison: splitting of the m translated vacua and residue purity ==')
for f in ('tau_m4_nu8_phi_pi4.json', 'tau_m3_nu6_phi0.json'):
    dd = ld(f); m = dd['m']; P(' ', f)
    for r in dd['data']:
        L = r['L']; lv = sorted((e, x['K']) for x in r['levels'] for e in x['E'])
        vac = [e for e, K in lv if K % (L // m) == 0][:m]
        oth = min(e for e, K in lv if K % (L // m) != 0)
        P(f"   L={L} N={r['N']} gamma={r['gamma']}: vacuum spread {max(vac)-min(vac):.2e}  purity {r['purity']:.3f}"
          f"  lowest other-K level +{oth-lv[0][0]:.4f} (L^2*={(oth-lv[0][0])*L*L/(128/3 if m==3 else 1):.0f}/t)")

P('\n== T9. entanglement (NOT a valid c estimate here; see NUMERICS.md) ==')
for f in sorted(glob.glob('data/ent_*.json')):
    e = json.load(open(f)); P(f"  {f}: L={e['L']} N={e['N']} J={e['J']} lam={e['lam']} comp={e['comp']} c_fit={e['c_fit']:.2f} S(L/2)={e['S'][-1]:.2f}")
open('results.txt', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
