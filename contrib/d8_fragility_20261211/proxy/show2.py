import sys, json
for f in sys.argv[1:]:
    for l in open(f):
        if l.startswith('=='): print(l.strip()); continue
        try: d = json.loads(l)
        except Exception: continue
        xi = d['xi']; keys = ['[0, 0]', '[1, 0]', '[0, 1]', '[2, 0]', '[1, 1]', '[-1, 1]']
        print(' chi', d['chi'], 'E=%.6f S=%.3f ne=%.3f no=%.3f tr=%.0e' % (d['E'], d['S'], d['n_even'], d['n_odd'], d['trunc']),
              {k: round(xi[k], 1) for k in keys if xi.get(k)}, 't=%.0f' % d['time'])
