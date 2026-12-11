"""Tables for NOTES: winners vs L, composition gaps, E(N) at fixed L."""
import json, glob, numpy as np
D = {}
for f in glob.glob('data/ed_L*_N*.json'):
    r = json.load(open(f)); D[(r['L'], r['N'])] = r
def tup(k): return tuple(int(x) for x in (k.split(',') if ',' in k else k))
def key(c): return ''.join(map(str, c))
for J in ['0.25', '0.5', '1.0']:
    print(f'\n=== J={J}: E_min(N) at fixed L (best composition), second differences')
    for L in sorted({l for l, n in D}):
        Ns = sorted(n for l, n in D if l == L and J in D[(l, n)]['E'])
        Em = {n: min(D[(L, n)]['E'][J].values(), key=lambda v: v[0])[0] for n in Ns}
        wn = {n: min(D[(L, n)]['E'][J], key=lambda k: D[(L, n)]['E'][J][k][0]) for n in Ns}
        s = '  '.join(f'N={n}:{Em[n]:.4f}({wn[n]})' for n in Ns)
        d2 = '  '.join(f'd2E(N={n})*L={(Em[n+1]+Em[n-1]-2*Em[n])*L:+.3f}' for n in Ns if n - 1 in Em and n + 1 in Em)
        d22 = '  '.join(f'[E(N+2)+E(N-2)-2E(N)]*L/4(N={n})={(Em[n+2]+Em[n-2]-2*Em[n])*L/4:+.3f}' for n in Ns if n - 2 in Em and n + 2 in Em)
        print(f'L={L}: {s}\n     {d2}\n     {d22}')
    print(f'--- J={J}: composition gaps relative to the winner, N=L/6')
    for (L, N) in sorted(D):
        if 6 * N != L: continue
        E = {k: v[0] for k, v in D[(L, N)]['E'][J].items()}; w = min(E, key=E.get)
        nb = []
        cw = tup(w)
        for a in range(3):
            for b in range(3):
                if a != b and cw[a] > 0:
                    c = list(cw); c[a] -= 1; c[b] += 1; nb.append(key(sorted(c, reverse=True)))
        nb = sorted(set(nb), key=lambda k: E[k])
        print(f'L={L} winner {w}: one-move neighbours ' + ' '.join(f'{k}:{E[k]-E[w]:+.4f}(xL {L*(E[k]-E[w]):.2f})' for k in nb))
