"""Compare the adversary Typhon results (runs/typhon/species-adv-*/results) with the stored energies and compute
thresholds for OBC, n = 2 odd N, and momentum-restricted (K = 0, K = pi) ring energies.  Pure Python."""
import json, glob, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from adv_thresholds import load, threshold, nparts
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..'))
stored = load()
recs = []
for fn in sorted(glob.glob(os.path.join(ROOT, 'runs/typhon/species-adv-[AB]-*/results/*.jsonl'))):
    for l in open(fn): recs.append(json.loads(l))

def th(E, n):
    lin = [a / (n - 1) for a in range(n)]; one = [0.0] * (n - 1) + [1.0]
    return threshold(E, lin)[0], threshold(E, one)[0]

print('== ring energies vs stored ==')
md = 0
for r in recs:
    if r['mode'] == 'energies' and r['bc'] == 'pbc' and (r['n'], r['N']) in stored:
        d = abs(r['E'] - stored[(r['n'], r['N'])][tuple(r['content'])]); md = max(md, d)
        if r['dim'] > 1e6 or r['n'] in (6, 7): print(r['n'], r['N'], r['content'], r['dim'], f"{r['E']:.12f}", f'diff {d:.1e}')
print('max |dE| ring vs stored:', md)
E412 = {tuple(r['content']): r['E'] for r in recs if r['mode'] == 'energies' and r['bc'] == 'pbc' and (r['n'], r['N']) == (4, 12)}
if len(E412) == len(list(nparts(12, 4))):
    a, b = th(E412, 4); print(f'n=4 N=12 independent thresholds: n2Dc_lin={16 * a:.4f} n2Dc_one={16 * b:.4f}')

print('== n = 2 odd N (ring) ==')
for N in (5, 7, 9, 11, 13):
    E = {tuple(r['content']): r['E'] for r in recs if r['mode'] == 'energies' and r['n'] == 2 and r['N'] == N}
    if E:
        ks = [(N - E[(N - k, k)]) / k for k in range(1, N // 2 + 1)]
        print(f'N={N}: Dc = max_k (N-E_k)/k = {max(ks):.6f} (k=1: {ks[0]:.6f}); 2+2cos(pi/N) = '
              f'{2 + 2 * __import__("math").cos(__import__("math").pi / N):.6f}')

print('== OBC thresholds ==')
obc = {}
for r in recs:
    if r['mode'] == 'energies' and r['bc'] == 'obc': obc.setdefault((r['n'], r['N']), {})[tuple(r['content'])] = r['E']
for (n, N), E in sorted(obc.items()):
    if n == 2:
        print(f'n=2 N={N} OBC: Dc = {max((N - 1 - E[(N - k, k)]) / k for k in range(1, N // 2 + 1)):.4f}'); continue
    a, b = th(E, n); e0 = min(E.values())
    gs = sorted([p for p in E if E[p] - e0 < 1e-8], reverse=True)
    print(f'n={n} N={N} OBC: n2Dc_lin={a * n * n:.2f} n2Dc_one={b * n * n:.2f} ground contents {gs}  '
          f'(ring: {stored[(n, N)] and " ".join(f"{x * n * n:.2f}" for x in th(stored[(n, N)], n))})')

print('== momentum-restricted ring energies ==')
mom = {}
for r in recs:
    if r['mode'] == 'momentum': mom.setdefault((r['n'], r['N']), {})[tuple(r['content'])] = r
for (n, N), d in sorted(mom.items()):
    E = {p: r['E'] for p, r in d.items()}
    E0 = {p: r['E_K0'] for p, r in d.items()}
    out = [f'free K: {" ".join(f"{x * n * n:.2f}" for x in th(E, n))}', f'K=0: {" ".join(f"{x * n * n:.2f}" for x in th(E0, n))}']
    if N % 2 == 0:
        Ep = {p: (r['E_Kpi'] if r['E_Kpi'] is not None else 1e9) for p, r in d.items()}
        out.append(f'K=pi: {" ".join(f"{x * n * n:.2f}" for x in th(Ep, n))}')
    md = max(abs(r['E'] - stored[(n, N)][p]) for p, r in d.items())
    nz = [p for p, r in d.items() if r.get('cosK_ground') is not None and r['cosK_ground'] < 0.999 and min(p) > 0]
    print(f'n={n} N={N}: n2Dc (lin one): ' + ' | '.join(out) + f' | max dE vs stored {md:.1e} | full contents with K!=0 ground: {len(nz)}')
