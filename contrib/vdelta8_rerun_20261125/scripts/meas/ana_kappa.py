"""Staggered part of <kap_i kap_j> (window-averaged with (-1)^r) against r for each reference, and the local exponent."""
import json,sys,numpy as np
for fn in sys.argv[1:]:
    d=json.load(open(fn)); L=d['L']; print('==',fn.split('/')[-1],'L=%d'%L)
    for i in d['refs']:
        kk=np.array(d['kk'][str(i)]); r=kk[:,0].astype(int)-i; v=kk[:,1]; out=[]
        for r0 in (16,24,32,48,64,96,128,160):
            s=(r>=r0-4)&(r<=r0+4)
            if s.sum()<9 or i+r0>L-L//16: continue
            out.append((r0,np.mean(v[s]*(-1.0)**r[s]),np.mean(v[s])))
        print('  i=%d '%i+' '.join('r=%d:%+.2e(u%+.0e)'%o for o in out))
