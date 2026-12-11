"""Markdown table of the literal-check results: margin/Delta = (lowest non-legal energy - ref)/Delta."""
import json, sys
print('| design | r_p | L | seed | scale | l divides L | ref | legal spec err | leakage | zeroP<=>legal | kappa=0.5 | 1 | 2 | 4 | 5 | proof ineq. holds |')
print('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
for fn in sys.argv[1:]:
    for line in open(fn):
        o = json.loads(line)
        m = {r['kappa']: r['margin_over_Delta'] for r in o['runs']}
        ok = all(r['proof_ok'] for r in o['runs'])
        cells = ['%.2f' % m[k] if k in m else '-' for k in (0.5, 1, 2, 4, 5)]
        lse = o.get('legal_spec_err')
        print('| %s | %d | %d | %d | %g | %s | %s | %s | %d | %s | %s | %s |' % (
            o['design'], o['rp'], o['L'], o['seed'], o['scale'], 'yes' if o['n_legal'] else 'no', o['refname'],
            '%.0e' % lse if lse is not None else '-', o['leakage_moves'], o['zeroP_iff_legal'], ' | '.join(cells), ok))
