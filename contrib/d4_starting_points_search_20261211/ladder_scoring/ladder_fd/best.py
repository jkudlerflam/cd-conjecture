"""Content landscape from data/spec_POINT.jsonl: lowest level over k per content, for each (L,N)."""
import os
import sys, json, collections
for name in sys.argv[1:]:
    recs = [json.loads(l) for l in open(os.environ.get('LFD_OUT', 'data') + '/spec_%s.jsonl' % name)]
    by = collections.defaultdict(dict)
    for r in recs:
        key = (r['L'], r['N']); c = r['cont']
        if c not in by[key] or r['E'][0] < by[key][c][0]: by[key][c] = (r['E'][0], r['k'])
    for key in sorted(by):
        s = sorted(by[key].items(), key=lambda x: x[1][0])
        print(name, 'L=%d N=%d' % key, '  '.join('%s %.4f(k%d)' % (c, e, k) for c, (e, k) in s[:12]))
