import sys, json
for f in sys.argv[1:]:
    for l in open(f):
        if l.startswith('=='): print(l.strip()); continue
        try: d = json.loads(l)
        except Exception: continue
        x = d['xi']
        print(' ', d['chi'], 'E=%.6f S=%.3f tr=%.0e' % (d['E'], d['S'], d['trunc']),
              'xi0=%.1f xi1=%.1f xi2=%.1f' % (x['0'][0], x['1'][0], x['2'][0]), 't=%.0f' % d['time'])
