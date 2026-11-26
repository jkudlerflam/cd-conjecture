"""Table of R4 for the V/Delta = 40 states (sym40_n316 and p153_n316, L = 128) against chi: connected and raw, demodulated at
pi and at the measured Q, N2 at the same separations, the one-point amplitudes, and Q - pi.  usage: python vd40_table.py"""
import sys,glob,re,numpy as np
sys.argv=['x']
import ana_anom2 as A
def key(f):
    m=re.search(r'(a40|p153n)_L128_P(\d)_(chi(\d+)|final)',f); return (m.group(1),int(m.group(2)),int(m.group(4)) if m.group(4) else 9999)
fs=sorted(set(glob.glob('m/a40_L128_P*_anom.json')+glob.glob('m/p153n_L128_P*_anom.json')),key=key)
print('# R4 = |pi harmonic of A2| / |pi harmonic of N2|, centred pairs, r = 8, 16, 32, 64; conn = one-point products subtracted, raw = not.')
print('# a40 = sym40_n316 (staggered gauge, real), p153n = p153_n316 (h_z = -19.97598879265652, no gauge, complex). final = end of the run.')
for f in fs:
    r,L,one,rows=A.load(f); chi=r.get('chi')
    for d in (2,3):
        dN,dA=A.momenta(L,one,rows,d)
        c=[A.r4(L,one,rows,d,s,dN,dA,True,'pi') for s in (4,8,16,32)]
        u=[A.r4(L,one,rows,d,s,dN,dA,False,'pi') for s in (4,8,16,32)]
        cq=[A.r4(L,one,rows,d,s,dN,dA,True,'Q') for s in (4,8,16,32)]
        uq=[A.r4(L,one,rows,d,s,dN,dA,False,'Q') for s in (4,8,16,32)]
        js=np.array(sorted(one[d])); fv=np.array([one[d][j] for j in js]); sel=(js+d/2>=3*L/8)&(js+d/2<=5*L/8)
        x=np.linalg.lstsq(np.stack([np.ones(sel.sum()),(-1.0)**js[sel]],1).astype(complex),fv[sel],rcond=None)[0]
        print('%-30s chi=%4d d=%d Q-pi=%+.4f | conn pi %s | raw pi %s | conn Q %s | raw Q %s | N2 %s | <D_j> central quarter: pi %.2e, uniform %.2e'%(
            f.split('/')[-1].replace('_anom.json',''),chi,d,dN,' '.join('%.3f'%z[0] for z in c),' '.join('%.3f'%z[0] for z in u),' '.join('%.3f'%z[0] for z in cq),' '.join('%.3f'%z[0] for z in uq),' '.join('%.2e'%z[2] for z in c),abs(x[1]),abs(x[0])))
