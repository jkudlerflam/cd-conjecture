"""Collect m4c_dmrg.py outputs and apply the convergence filters (pure Python; runs on the Mac too).

usage: python analyze_c.py [--profiles] PATH [PATH ...]
       PATH = a results directory (every *_L*.json in it) or a single JSON file.

The same (J, c3, L) can appear in several runs (v1 partial, v2 final). The record whose sectors reach the highest
final chi is kept (ties: more stages); the dropped duplicates are listed.

Per (J, c3, L): ground sector = lowest E at the largest chi reached by all computed sectors.  A size is CONVERGED iff,
between its last two chi stages in that sector, max_bond |dS| < 0.01 and |dE| < 1e-4 * max(1, |E|) and the last stage's
max truncation error < 1e-5.  The sector pair 0 vs 2 is only called resolved if |E0 - E2| exceeds both dE values.
c estimates: Calabrese-Cardy profile fits per size ('all' and 'central' windows), midpoint pairs between consecutive
converged sizes, and a slope fit of S_mid vs ln L over all converged sizes.

Verdict rule (README): a c is assigned for a (J, c3) only if the three estimators agree within 10 % over at least three
converged sizes and the CC fit does not drift with L (taken here as: CC fits at the converged sizes within 10 % of
their mean).  Otherwise 'undecided'.

Extra diagnostics, never used for the verdict:
  * pairs in a fixed sector (Z = 0 at every size), since the ground sector changes between L = 48 and L = 64;
  * for unconverged sizes whose S_mid increased monotonically along the whole chi ladder, the chi-final S_mid is a
    heuristic lower bound, and a pair (converged L1 -> unconverged L2) gives a heuristic lower bound on 6 dS / dlnL."""
import glob, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cfit

DS_TOL, DE_REL, TERR_TOL, AGREE = 0.01, 1e-4, 1e-5, 0.10


def load(paths):
    recs = {}
    dropped = []
    for p in paths:
        files = sorted(glob.glob(os.path.join(p, '*_L*.json'))) if os.path.isdir(p) else [p]
        for f in files:
            try: r = json.load(open(f))
            except Exception: continue
            if 'info' not in r or 'sectors' not in r: continue
            I = r['info']; key = (I['J'], round(I['c3'], 4), I['L'])
            secs = {z: s['stages'] for z, s in r['sectors'].items() if s['stages']}
            if not secs: continue
            rank = (min(st[-1]['chi'] for st in secs.values()), sum(len(st) for st in secs.values()))
            src = os.path.relpath(f)
            if key in recs and recs[key][0] >= rank:
                dropped.append((src, recs[key][2])); continue
            if key in recs: dropped.append((recs[key][2], src))
            recs[key] = (rank, secs, src)
    return recs, dropped


def conv_of(st):
    last = st[-1]
    return (len(st) >= 2 and last.get('dS_max') is not None and last['dS_max'] < DS_TOL
            and abs(last.get('dE', 1)) < DE_REL * max(1, abs(last['E'])) and last['terr'] < TERR_TOL)


def sm3(S):
    """Midpoint entropy smoothed over the midpoint bond and its two block neighbours, (S[m-1] + 2 S[m] + S[m+1]) / 4.
    Diagnostic for the midpoint dip/peak (an oscillation with a period longer than one block) seen in the profiles."""
    m = len(S) // 2
    return (S[m - 1] + 2 * S[m] + S[m + 1]) / 4


def fmt(v, f):
    return (f % v) if isinstance(v, (int, float)) else '-'


def main(argv):
    profiles = '--profiles' in argv
    paths = [a for a in argv if a != '--profiles']
    recs, dropped = load(paths)
    for a, b in dropped: print(f'# superseded: {a}  (kept {b})')
    groups = {}
    for (J, c3, L), (rank, secs, src) in recs.items(): groups.setdefault((J, c3), []).append((L, secs, src))
    for (J, c3) in sorted(groups):
        print(f'\n== J = J2 = {J}, c3 = {c3} ==')
        print('   L  Z  chi   E               dE        max|dS|   terr      S_mid   cCC(all) cCC(cen) conv  <n_a> (a=0..3)')
        ground = []; z0series = []
        for L, secs, src in sorted(groups[(J, c3)], key=lambda t: t[0]):
            chi = min(st[-1]['chi'] for st in secs.values())
            at = {z: [x for x in st if x['chi'] <= chi] for z, st in secs.items()}
            E = {z: st[-1]['E'] for z, st in at.items()}
            zg = min(E, key=E.get)
            for z in sorted(at):
                st = at[z]; x = st[-1]; c = conv_of(st)
                print(f"{L:4d} {z:>2} {x['chi']:5d} {x['E']:.10f} {fmt(x.get('dE'), '%9.1e'):>9} {fmt(x.get('dS_max'), '%9.1e'):>9} "
                      f"{x['terr']:9.1e} {x['Smid']:7.4f} {x['cc_all']['c']:8.3f} {x['cc_central']['c']:8.3f}  "
                      f"{'yes' if c else 'NO '}  {[round(v, 3) for v in x['Rtot']]}{'  <- ground' if z == zg and len(at) > 1 else ''}")
                mono = all(b['Smid'] >= a['Smid'] for a, b in zip(st, st[1:]))
                mono3 = all(sm3(b['S']) >= sm3(a['S']) for a, b in zip(st, st[1:]))
                row = dict(L=L, z=z, Smid=x['Smid'], Sm3=sm3(x['S']), mono3=mono3, c_all=x['cc_all']['c'], c_cen=x['cc_central']['c'], conv=c, mono=mono,
                           S=x['S'], dE=x.get('dE'))
                if z == zg: ground.append(row)
                if z == '0': z0series.append(row)
                if profiles and (c or z == zg): print('       S profile:', ' '.join(f'{s:.4f}' for s in x['S']))
            if len(at) == 1:
                print(f'       only sector {zg} computed at L = {L}: ground sector NOT checked')
            else:
                gaps = sorted((E[z] - E[zg], z) for z in E if z != zg)
                res = all(g > max(abs(at[z][-1].get('dE') or 1), abs(at[zg][-1].get('dE') or 1)) for g, z in gaps)
                print(f'       sector gaps above Z={zg}: {[(z, round(g, 6)) for g, z in gaps]} '
                      f"{'(resolved)' if res else '(UNRESOLVED)'}; src {src}")
        for label, ser in (('ground sector', ground), ('Z = 0 only (diagnostic)', z0series)):
            ok = [x for x in ser if x['conv']]
            print(f'  [{label}] converged sizes: {[(x["L"], x["z"]) for x in ok]}')
            pairs = [(a['L'], b['L'], cfit.c_pair(a['L'], a['Smid'], b['L'], b['Smid'])) for a, b in zip(ok, ok[1:])]
            for a, b, c in pairs: print(f'    c_mid {a}->{b}: {c:.3f}')
            if label == 'ground sector':
                slope = None
                if len(ok) >= 3:
                    X = [math.log(x['L']) / 6 for x in ok]; slope, _, rms = cfit._linfit(X, [x['Smid'] for x in ok])
                    print(f'    S_mid vs ln L slope over {[x["L"] for x in ok]}: c = {slope:.3f} (rms {rms:.2e})')
                ests = [x['c_all'] for x in ok] + [x['c_cen'] for x in ok] + [c for _, _, c in pairs] + ([slope] if slope else [])
                verdict = 'undecided'
                if len(ok) >= 3:
                    m = sum(ests) / len(ests); cc = [x['c_all'] for x in ok]; mc = sum(cc) / len(cc)
                    if all(abs(e - m) <= AGREE * abs(m) for e in ests) and all(abs(e - mc) <= AGREE * abs(mc) for e in cc):
                        verdict = f'c = {m:.2f}'
                why = (f'only {len(ok)} converged size(s); rule needs >= 3' if len(ok) < 3 else
                       f'estimators span {min(ests):.2f}..{max(ests):.2f}')
                print(f'    VERDICT: {verdict}' + ('' if verdict != 'undecided' else f'  ({why})'))
            if ok:
                ref = ok[-1]
                for x in ser:
                    if x['L'] > ref['L'] and not x['conv']:
                        tag = 'S_mid monotone in chi' if x['mono'] else 'S_mid NOT monotone in chi: no bound'
                        print(f"    heuristic lower bound {ref['L']}->{x['L']} (unconverged, {tag}): "
                              f"c >= {cfit.c_pair(ref['L'], ref['Smid'], x['L'], x['Smid']):.2f}")
                        tag3 = 'monotone' if x['mono3'] else 'NOT monotone: no bound'
                        print(f"      same with 3-bond smoothed midpoint ({tag3}): "
                              f"c >= {cfit.c_pair(ref['L'], ref['Sm3'], x['L'], x['Sm3']):.2f}")


if __name__ == '__main__':
    main(sys.argv[1:])
