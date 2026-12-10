"""Best designs found per d, with the full finite check (CONS, EXCL, FIELD, SPACING G>=2l). Writes designs.json.
Previous compiler (cross-bifix-free, range 2l) for comparison."""
import json
from gated import general_gate
from table_gate import TableGate
B = lambda s: int(s, 2)
prev = {2: 10, 3: 12, 4: 14, 5: 14, 6: 16, 7: 16, 8: 16, 9: 18}
designs = []
def thermo(d):   # words 0^(d+1-a) 1^a, a=1..d ; gate = two words + first bit of the next
    l = d+1; return TableGate([(1 << a) - 1 for a in range(1, d+1)], l, 0, 1)
for d in (2, 3, 4):
    designs.append((d, 'thermometer words 0^(d+1-a)1^a, gate = two words + next bit', thermo(d)))
designs.append((5, 'sync bits u=01 after 3 data bits (l=5), window from 2 bits before',
                general_gate(5, [0, 1, 2], (0, 1), -2, 10, [B(x) for x in ['000', '010', '011', '100', '110']])))
designs.append((6, 'sync bits u=01 after 3 data bits (l=5), window from 2 bits before',
                general_gate(5, [0, 1, 2], (0, 1), -2, 10, [B(x) for x in ['000', '001', '100', '101', '110', '111']])))
designs.append((7, 'sync bits u=001 after 3 data bits (l=6), window from 1 bit before to 3 after',
                general_gate(6, [0, 1, 2], (0, 0, 1), -1, 12, [B(x) for x in ['000', '010', '011', '100', '101', '110', '111']])))
designs.append((8, 'code 01x (l=6), gate = two words + next 2 bits',
                TableGate([B(w) for w in ['010000', '011000', '010100', '011100', '010110', '011010', '011110', '010111']], 6, 0, 2)))
out = []
for d, desc, g in designs:
    c = g.check(); ok = c['ok'] and c['G'] >= 2*g.l
    words = ([format(w, '0%db' % g.l) for w in g.W] if hasattr(g, 'W') else None)
    rec = dict(d=d, range=g.r, word_length=g.l, previous_range=prev[d], description=desc, words=words,
               pattern=None if hasattr(g, 'W') else [v if not isinstance(v, tuple) else 'F%d.%d' % v for v in g.p],
               alphabet=None if hasattr(g, 'W') else [format(a, '0%db' % g.m) for a in g.A],
               CONS=c['CONS'], EXCL=c['EXCL'], FIELD=c['FIELD'], G=c['G'], SPACING=c['G'] >= 2*g.l, all_conditions=ok)
    print(json.dumps(rec)); out.append(rec)
json.dump(out, open('designs.json', 'w'), indent=1)
