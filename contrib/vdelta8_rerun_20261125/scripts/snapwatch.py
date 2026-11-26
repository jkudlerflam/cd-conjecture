"""Copy a run's checkpoint (and a status=snapshot copy of its json) when a chi stage completes.
usage: python snapwatch.py tag ; stage ends at hist lengths 6, 8, 10 (chi 128, 192, 256 of the 2-sweep schedule)."""
import sys, json, time, shutil, os
tag = sys.argv[1]; ends = {6: 128, 8: 192, 10: 256}; done = set()
while len(done) < len(ends):
    try:
        j = json.load(open('out/%s.json' % tag)); n = len(j['hist'])
    except Exception:
        time.sleep(20); continue
    for k, chi in ends.items():
        if k not in done and n >= k:
            if n == k and j['hist'][-1]['chi'] == chi:
                shutil.copy('out/ckpt/%s.npz' % tag, 'out/ckpt/%s_chi%d.npz' % (tag, chi))
                json.dump(dict(cfg=j['cfg'], hist=j['hist'], status='snapshot'), open('out/%s_chi%d.json' % (tag, chi), 'w'))
                print('snap', tag, chi, time.ctime(), flush=True)
            else:
                print('missed', tag, chi, n, flush=True)
            done.add(k)
    if j.get('status') == 'done':
        break
    time.sleep(20)
