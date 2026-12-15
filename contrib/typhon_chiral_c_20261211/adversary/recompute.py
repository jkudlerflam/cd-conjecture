"""Adversary: independent recomputation from raw v2 JSONL (pure Python)."""
import json, glob, math, os, sys
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'runs', 'typhon')
D = {}
for f in sorted(glob.glob(os.path.join(ROOT, 'chiralc-*-v2-20261211T163749Z', 'results', '*.jsonl'))):
    lines = [json.loads(l) for l in open(f) if l.strip()]
    for r in lines[1:]:
        D[(r['tag'], r['L'], r['lam'], r['chi'])] = r
tags = sorted({k[0] for k in D})
LN2 = math.log(2)
def g(t, L, lam, chi, key): return D[(t, L, lam, chi)][key]
for t in tags:
    Ls = sorted({k[1] for k in D if k[0] == t}); L1, L2 = Ls
    lams = sorted({k[2] for k in D if k[0] == t})
    ch = lambda L: sorted({k[3] for k in D if k[0] == t and k[1] == L})
    c1, c2 = ch(L1), ch(L2)
    print(f'== {t}  L={L1},{L2} chis {c1} {c2}')
    for lam in lams:
        out = []
        for (a, b) in [(c1[-1], c2[-1]), (c1[-2], c2[-2]), (c1[-1], c2[-2]), (c1[-2], c2[-1])]:
            s1 = g(t, L1, lam, a, 'dS_mid'); s2 = g(t, L2, lam, b, 'dS_mid')
            z1 = g(t, L1, 0.0, a, 'dS_mid'); z2 = g(t, L2, 0.0, b, 'dS_mid')
            raw = 6 * (s2 - s1) / LN2; sub = 6 * ((s2 - z2) - (s1 - z1)) / LN2
            out.append(f'({a},{b}) raw {raw:+.2f} sub {sub:+.2f}')
        # raw S_mid chi-drift at each L, and control drift
        d = []
        for L, cc in ((L1, c1), (L2, c2)):
            r = [g(t, L, lam, c, 'S_mid') for c in cc]; z = [g(t, L, 0.0, c, 'S_mid') for c in cc]
            d.append(f'L{L} S_mid ' + ' '.join(f'{x:.3f}' for x in r) + ' | ctl ' + ' '.join(f'{x:.3f}' for x in z))
        E1 = g(t, L1, lam, c1[-1], 'E'); E2 = g(t, L2, lam, c2[-1], 'E')
        E2p = g(t, L2, lam, c2[-2], 'E')
        sw = [g(t, L, lam, c, 'sweeps') for L, cc in ((L1, c1), (L2, c2)) for c in cc]
        print(f' lam {lam}: ' + '; '.join(out))
        print('    ' + ' || '.join(d))
        print(f'    E(2L)-2E(L)={E2-2*E1:+.3f}  E/L: {E1/L1:.5f} {E2/L2:.5f}  dE2L(chi)={E2-E2p:+.2e} sweeps={sw}')
