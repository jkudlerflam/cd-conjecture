"""Collect m4c_dmrg.py outputs and apply the convergence filters (pure Python; runs on the Mac too).

usage: python analyze_c.py DIR [DIR ...]      (reads every *_L*.json written by m4c_dmrg.py)

Per (J, c3, L): ground sector = lowest E at the largest chi reached by all sectors.  A size is CONVERGED iff, between
its last two chi stages in that sector, max_bond |dS| < 0.01 and |dE| < 1e-4 * max(1, |E|) and the last stage's
max truncation error < 1e-5.  The sector pair 0 vs 2 is only called resolved if |E0 - E2| exceeds both dE values.
c estimates: Calabrese-Cardy profile fits per size ('all' and 'central' windows) and midpoint pairs between
consecutive converged sizes, plus a slope fit of S_mid vs ln L over all converged sizes."""
import glob, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cfit

DS_TOL, DE_REL, TERR_TOL = 0.01, 1e-4, 1e-5
rows = {}
for d in sys.argv[1:]:
    for f in sorted(glob.glob(os.path.join(d, '*_L*.json'))):
        try: r = json.load(open(f))
        except Exception: continue
        if 'info' not in r or 'sectors' not in r: continue
        I = r['info']; key = (I['J'], round(I['c3'], 4))
        secs = {z: s['stages'] for z, s in r['sectors'].items() if s['stages']}
        if not secs: continue
        chi = min(st[-1]['chi'] for st in secs.values())
        at = {z: [x for x in st if x['chi'] <= chi] for z, st in secs.items()}
        E = {z: st[-1]['E'] for z, st in at.items()}
        z0 = min(E, key=E.get); st = at[z0]; last = st[-1]
        conv = (len(st) >= 2 and last.get('dS_max', 1) < DS_TOL and abs(last.get('dE', 1)) < DE_REL * max(1, abs(last['E']))
                and last['terr'] < TERR_TOL)
        others = sorted((E[z] - E[z0], z) for z in E if z != z0)
        resolved = all(de > max(abs(at[z][-1].get('dE', 1)), abs(last.get('dE', 1))) for de, z in others)
        rows.setdefault(key, []).append(dict(L=I['L'], z=z0, chi=last['chi'], E=last['E'], dE=last.get('dE'), dS=last.get('dS_max'),
                                             terr=last['terr'], Smid=last['Smid'], c_all=last['cc_all']['c'],
                                             c_cen=last['cc_central']['c'], conv=conv, gap_to_other=others, resolved=resolved,
                                             file=os.path.basename(f)))
for key in sorted(rows):
    J, c3 = key
    print(f'== J = J2 = {J}, c3 = {c3} ==')
    print(' L   z  chi    E              dE        max|dS|   terr      S_mid   c_CC(all) c_CC(cen) conv  sector gap')
    rs = sorted(rows[key], key=lambda x: x['L'])
    for x in rs:
        fmt = lambda v, f: (f % v) if isinstance(v, (int, float)) else '   -    '
        print(f"{x['L']:4d} {x['z']:>2} {x['chi']:5d} {x['E']:.10f} {fmt(x['dE'], '%9.1e')} {fmt(x['dS'], '%9.1e')} {x['terr']:9.1e} "
              f"{x['Smid']:7.4f} {x['c_all']:8.3f} {x['c_cen']:8.3f}   {'yes' if x['conv'] else 'NO '}  "
              f"{[(z, round(de, 6)) for de, z in x['gap_to_other']]}{'' if x['resolved'] else ' (unresolved)'}")
    ok = [x for x in rs if x['conv']]
    for a, b in zip(ok, ok[1:]):
        print(f"  c_mid {a['L']}->{b['L']}: {cfit.c_pair(a['L'], a['Smid'], b['L'], b['Smid']):.3f}")
    if len(ok) >= 3:
        X = [math.log(x['L']) / 6 for x in ok]; c, b, res = cfit._linfit(X, [x['Smid'] for x in ok])
        print(f'  S_mid vs ln L over converged sizes {[x["L"] for x in ok]}: c = {c:.3f} (rms {res:.2e})')
    if not ok: print('  no converged size: no c assigned')
