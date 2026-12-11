"""Compare smoke outputs with the known repo numbers and with each other; writes smoke_summary.json and prints PASS/FAIL.
Known values: L=32 N=4 composition 1111, J=J2=0.1, no K3: E/t = 0.43211303 (midrange_scoring/dmrg/NOTES.md validation).
L=48 N=6, J=J2=0.1, all compositions: 0.190370 without K3 (100% 1221), 0.188403 with +-(2/3)J K3
(adversarial_audit_20261211/sweep10/midrange_scoring_chiral_toy.md, own ED, dim 1,107,568)."""
import json, os, sys
R = sys.argv[1]
ld = lambda f: json.load(open(os.path.join(R, f)))
rows = []
def chk(name, got, ref, tol):
    ok = got is not None and abs(got - ref) <= tol
    rows.append(dict(check=name, got=got, ref=ref, tol=tol, ok=ok)); print(('PASS ' if ok else 'FAIL ') + f'{name}: {got} vs {ref} (tol {tol})')
e32 = ld('smoke_ed_L32.json'); e48 = ld('smoke_ed_L48.json')
chk('ED L32 1111 c3=0 vs NOTES', e32['comp']['1111_c3=0']['E'][0], 0.43211303, 5e-8)
ed48 = {z: e48['sectors'][z] for z in e48['sectors']}
chk('ED L48 min_z c3=0 vs audit', min(ed48[z]['c3=0']['E'][0] for z in ed48), 0.190370, 6e-7)
chk('ED L48 min_z c3=+2/3 vs audit', min(ed48[z]['c3=+2/3']['E'][0] for z in ed48), 0.188403, 6e-7)
for z in ed48:
    chk(f'ED L48 z={z} gauge c3=+-2/3', ed48[z]['c3=-2/3']['E'][0], ed48[z]['c3=+2/3']['E'][0], 1e-9)
if '2' in ed48 and '4' in ed48: chk('ED L48 mirror z=2 vs z=4', ed48['4']['c3=+2/3']['E'][0], ed48['2']['c3=+2/3']['E'][0], 1e-9)
TOL = {'smoke_dmrg_L32_bs8.json': 1e-7, 'smoke_dmrg_L48_bs8.json': 2e-3, 'smoke_dmrg_L48_bs12.json': 2e-3}
for f, ed in (('smoke_dmrg_L32_bs8.json', e32), ('smoke_dmrg_L48_bs8.json', e48), ('smoke_dmrg_L48_bs12.json', e48)):
    if not os.path.exists(os.path.join(R, f)): rows.append(dict(check=f, ok=False, missing=True)); print('FAIL missing', f); continue
    d = ld(f)
    for z, s in d['sectors'].items():
        if z in ed['sectors'] and s['stages']:
            st = s['stages'][-1]
            chk(f'{f} z={z} chi={st["chi"]} terr={st["terr"]:.1e} DMRG vs ED (c3=+2/3)', st['E'], ed['sectors'][z]['c3=+2/3']['E'][0], TOL[f])
f = 'smoke_dmrg_L32_bs8_product.json'
if os.path.exists(os.path.join(R, f)):   # diagnostic only: single product start can lock into a decoupled block
    d = ld(f); print('INFO L32 z=0 single-product start E =', d['sectors']['0']['stages'][-1]['E'], '(ED', e32['sectors']['0']['c3=+2/3']['E'][0], ')')
for f in ('smoke_dmrg_L48_bs8.json', 'smoke_dmrg_L48_bs12.json', 'smoke_timing_L64_J0.25.json'):
    if os.path.exists(os.path.join(R, f)):
        d = ld(f); print('INFO', f, 'mpo_chi', max(d['info']['mpo_chi']), {z: [(x['chi'], round(x['E'], 7), f"{x['terr']:.1e}", x['sweeps'], x['sec'], round(x['Smid'], 3)) for x in s['stages']] for z, s in d['sectors'].items()})
json.dump(dict(rows=rows, all_ok=all(r['ok'] for r in rows)), open(os.path.join(R, 'smoke_summary.json'), 'w'), indent=1)
print('ALL OK' if all(r['ok'] for r in rows) else 'SOME CHECKS FAILED')
