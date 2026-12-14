"""Adversary: bond-choice sensitivity of the 'heuristic lower bounds' and CC fits, from raw JSON (own code).
Uses the last-chi stage of the Z = 0 sector (the sector used by the README for L >= 64)."""
import json, glob, math, os, sys
root = sys.argv[1] if len(sys.argv) > 1 else '../../../runs/typhon'
best = {}
for f in glob.glob(os.path.join(root, 'm4labels-*', 'results', '*_L*.json')):
    if 'smoke' in f or 'resumetest' in f: continue
    d = json.load(open(f)); i = d['info']
    for z, s in d['sectors'].items():
        st = s['stages'][-1]; key = (i['J'], i['c3'], i['L'], z)
        if key not in best or st['chi'] > best[key]['chi']: best[key] = dict(st, src=f.split('typhon/')[-1])
def lch(x, L): return math.log(2 * L / math.pi * math.sin(math.pi * x / L))
def ests(S, L):
    xs = [8 * (k + 1) for k in range(len(S))]; m = len(S) // 2
    cen = [(x, s) for x, s in zip(xs, S) if L / 4 <= x <= 3 * L / 4]
    return dict(mid=S[m], peak=max(S), smooth=(S[m-1] + 2 * S[m] + S[m+1]) / 4, pair=(S[m] + S[m-1]) / 2,
                cenS=sum(s for _, s in cen) / len(cen), cenX=sum(lch(x, L) for x, _ in cen) / len(cen))
def linfit(X, Y):
    n = len(X); mx = sum(X) / n; my = sum(Y) / n
    a = sum((x - mx) * (y - my) for x, y in zip(X, Y)) / sum((x - mx) ** 2 for x in X); return a
for (J, c3) in sorted({(k[0], k[1]) for k in best}):
    print(f'== J {J} c3 {c3}')
    for L in (48, 64, 96, 128):
        for z in ('0', '2'):
            if (J, c3, L, z) not in best: continue
            st = best[(J, c3, L, z)]; S = st['S']; xs = [8 * (k + 1) for k in range(len(S))]
            pts = list(zip(xs, S))[1:-1]
            cA = 6 * linfit([lch(x, L) for x, _ in pts], [s for _, s in pts])
            cen = [(x, s) for x, s in zip(xs, S) if L / 4 <= x <= 3 * L / 4]
            cC = 6 * linfit([lch(x, L) for x, _ in cen], [s for _, s in cen])
            print(f'  L{L} Z{z} chi{st["chi"]} npts all={len(pts)} cen={len(cen)} distinct-by-reflection={len(set(round(s,3) for _,s in pts))}  cCC all {cA:.3f} cen {cC:.3f}  Smid {S[len(S)//2]:.4f}')
    for L1, L2 in ((64, 96), (64, 128), (96, 128)):
        a, b = best.get((J, c3, L1, '0')), best.get((J, c3, L2, '0'))
        if not a or not b: continue
        e1, e2 = ests(a['S'], L1), ests(b['S'], L2); dl = math.log(L2 / L1)
        out = {k: 6 * (e2[k] - e1[k]) / dl for k in ('mid', 'peak', 'smooth', 'pair')}
        out['cenmean'] = 6 * (e2['cenS'] - e1['cenS']) / (e2['cenX'] - e1['cenX'])
        print(f'  pair {L1}->{L2}: ' + '  '.join(f'{k} {v:.2f}' for k, v in out.items()))
