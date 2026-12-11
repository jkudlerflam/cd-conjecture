"""Summarise logs/gapper_lit_*.jsonl into a markdown table (worst bond per ring and per-bond rows for l|L)."""
import json, sys, glob
rows = []
for f in sorted(glob.glob('logs/gapper_lit_d*.jsonl')):
    for line in open(f):
        rows.append(json.loads(line))
ks = ['0.25', '0.5', '1', '2', '4', '5']
def g(m, k):
    return m.get(k, m.get(k + '.0'))
print('| design | L | l divides L | bond | kappa=0.25 | 0.5 | 1 | 2 | 4 | 5 | legal spec err | leak | proof_ok |')
print('|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|')
seen = set()
for r in rows:
    key = (r['name'], r['L'], r['bond'])
    if key in seen: continue
    seen.add(key)
    m = r['margin_over_Delta']
    print('| %s | %d | %s | %s | %s | %s | %s | %s |' % (r['name'], r['L'], 'yes' if r['nlegal'] else 'no', r['bond'],
          ' | '.join('%.3f' % g(m, k) for k in ks), '%.0e' % r['legal_spec_err'] if 'legal_spec_err' in r else '-',
          r.get('leak', '-'), r['proof_ok']))
bad = [r for r in rows if not (r['proof_ok'] and r['herm'] == 0 and r['pen0_iff_legal'] and r.get('leak', 0) == 0
       and r.get('legal_spec_err', 0) < 1e-10)]
print('\nruns: %d, failing any check: %d' % (len(rows), len(bad)), file=sys.stderr)

# compact: worst bond per (design, L)
print('\n| design (range) | L | l divides L | #bonds | worst margin/Delta at kappa=0.5 | 1 | 2 | 4 | 5 | worst - (kappa-4) at kappa=4 | max legal spec err | leakage |')
print('|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|')
rng = {'d3': 6, 'd4': 7, 'd7': 9, 'd8': 10}
from collections import defaultdict
grp = defaultdict(list)
for r in rows:
    grp[(r['name'], r['L'])].append(r)
for (nm, L), rs in sorted(grp.items(), key=lambda x: (int(x[0][0][1:]), x[0][1])):
    w = {k: min(g(r['margin_over_Delta'], k) for r in rs) for k in ks}
    wb = {k: min(rs, key=lambda r: g(r['margin_over_Delta'], k))['bond'] for k in ks}
    err = max(r.get('legal_spec_err', 0) for r in rs); leak = max(r.get('leak', 0) for r in rs)
    print('| %s (%d) | %d | %s | %d | %s | %.3f | %.0e | %s |' % (nm, rng[nm], L, 'yes' if rs[0]['nlegal'] else 'no',
          len(rs), ' | '.join('%.3f (%s)' % (w[k], wb[k]) for k in ks[1:]), w['4'] - 0, err,
          leak if rs[0]['nlegal'] else '-'))
