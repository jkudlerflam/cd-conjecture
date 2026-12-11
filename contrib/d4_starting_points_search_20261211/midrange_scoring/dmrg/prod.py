"""Production: python prod.py q L J comps(c1;c2;..) chis(a,b,..) outfile [U] [word]
comps like 2222;3111 (digits) or 4,4,4,4;..  Writes one JSON list (appends per composition)."""
import sys, os, json, time, warnings
warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from dmrgrun import run
from occmodel import params
q, L = int(sys.argv[1]), int(sys.argv[2]); J = float(sys.argv[3])
comps = [tuple(int(x) for x in (c.split(',') if ',' in c else c)) for c in sys.argv[4].split(';')]
chis = tuple(int(x) for x in sys.argv[5].split(',')); out = sys.argv[6]
U = float(sys.argv[7]) if len(sys.argv) > 7 else 5.0
word = sys.argv[8] if len(sys.argv) > 8 else 'rr'
t = params(q)['t']
res = json.load(open(out)) if os.path.exists(out) else []
from occblock import BlockModel
M = BlockModel(q, L, J=J, U=U)
for c in comps:
    t0 = time.time()
    r, psi, _ = run(q, L, c, J, U=U, chis=chis, model=M, E_tol=1e-8, max_sweeps=10, min_sweeps=3, word=word)
    r['E_t'] = r['E'] / t
    for h in r['hist']: h['E_t'] = h['E'] / t
    # residue-count correlations between blocks (connected), from the middle block
    nb = psi.L; m = params(q)['m']; i0 = nb // 2 - 1
    R = np.array([psi.expectation_value(f'R{a}') for a in range(m)])
    corr = {}
    for a in range(m):
        cc = psi.correlation_function(f'R{a}', f'R{a}', sites1=[i0], sites2=list(range(i0, nb)))[0]
        corr[a] = (cc - R[a, i0] * R[a, i0:]).tolist()
    r['Rprof'] = R.tolist(); r['Rcorr'] = corr; r['word'] = word
    del r['n']
    res.append(r)
    print(q, L, J, c, 'E/t=%.8f' % r['E_t'], [(h['chi'], round(h['E_t'], 8), h['maxchi'], h['sweeps'], h['sec']) for h in r['hist']],
          'Smax=%.3f' % max(r['S']), flush=True)
    json.dump(res, open(out, 'w'))
