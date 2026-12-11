import json,glob,collections
for f in sorted(glob.glob('rscan_q*_L15.json')):
    d=json.load(open(f)); C=collections.Counter(); ex=0; best=None
    for r in d['results']:
        C[r.get('why') or ('clean' if r.get('clean') else 'ok-notclean')]+=1
        if r.get('ok') and r.get('exchange'):
            ex+=1
            if best is None or r['offdiag_residual']<best['offdiag_residual']: best=r
    print(f,len(d['results']),dict(C),'with exchange',ex)
    if best: print('  best',best['levels'],best['orders'],best['path'],best['exchange'],best['offdiag_residual'],best['residual_onebody_max'],best['residual_classes'],best['grading_kept'])
