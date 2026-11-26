import json,sys,glob
for f in sys.argv[1:]:
    print(f)
    for l in open(f):
        if l.startswith('{'):
            h=json.loads(l); print('  chi=%d al=%g E=%.10f tr=%.1e res=%.1e mv=%.0f/%d n=%.4f S6=%s t=%.0f'%(h['chi'],h['alpha'],h['E_phys'],h['trunc'],h['res_max'],h['mv_mean'],h['mv_max'],h['n_mid'],'%.5f'%h['Sbar6'] if 'Sbar6' in h else None,h['t']))
        else: print('  ',l.strip()[:200])
