"""Pipeline sanity: the direct range-8 exchange jet at order 6 must show up as span>7 EXCHANGE (q=3), and the
range-9 one as span>8 EXCHANGE (q=1)."""
from direct import jet
from composite import run
r3, _ = run(3, 15, {6: jet(3, 0.37)}, 7, verbose=False)
print('q3', [e for e in r3['span_gt_R'] if e['kind'] == 'EXCHANGE'])
r1, _ = run(1, 16, {6: jet(1, 0.37)}, 8, verbose=False)
print('q1', [e for e in r1['span_gt_R'] if e['kind'] == 'EXCHANGE'])
