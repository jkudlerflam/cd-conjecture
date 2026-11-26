"""Central-quarter c (REPORT 9.212) on the V/Delta family runs, per parity, with the chi ladder and the 9.212 filter.
usage: python ana_fam.py <outdir> <key> [key ...]"""
import sys,glob,json,re,os
import numpy as np
from ana import Xl,sbar,prof,ladder
def rows(outdir,key):
    R={}
    for fn in glob.glob(os.path.join(outdir,'%s_L*_P*.json'%key)):
        m=re.match(r'.*_L(\d+)_P(\d)\.json$',fn)
        if not m: continue
        j,L,lad=ladder(fn); R[(int(m.group(2)),L)]=(j.get('status'),lad)
    return R
def main(outdir,keys):
    for key in keys:
        R=rows(outdir,key); Ls=sorted({L for _,L in R})
        print('== %s'%key)
        for P in (0,1):
            for L in Ls:
                if (P,L) not in R: continue
                st,lad=R[(P,L)]
                if not lad: continue
                ch=sorted(lad); f=lad[ch[-1]]
                S=f['S']; sb=sbar(S,L)[0]
                ok=(f['dE']<1e-8*abs(f['E']) and f['dS']<1e-4)
                print(' P=%d L=%3d %s E=%.9f n=%.4f tr=%.1e dE=%.0e dSmid=%.0e filter=%s nsw=%d c_prof=%.3f Sbar:'%(P,L,st,f['E'],f['n'],f['tr'],f['dE'],f['dS'],'pass' if ok else 'FAIL',f['nsw'],prof(S,L)),
                      ' '.join('%d:%.5f'%(c,sbar(lad[c]['S'],L)[0]) for c in ch))
            for a,b in zip(Ls[:-1],Ls[1:]):
                pass
            pairs=[(64,128),(128,256),(64,96),(96,128),(128,192),(192,256),(256,512)]
            for a,b in pairs:
                if (P,a) in R and (P,b) in R:
                    la,lb=R[(P,a)][1],R[(P,b)][1]; out=[]
                    for c in sorted(set(la)&set(lb)):
                        x=sbar(la[c]['S'],a); y=sbar(lb[c]['S'],b); out.append('%d:%.3f'%(c,(y[0]-x[0])/(y[1]-x[1])))
                    print('   c(%d-%d) P=%d by chi: %s'%(a,b,P,' '.join(out)))
        # ground branch, parity gap
        for L in Ls:
            if (0,L) in R and (1,L) in R:
                e=[R[(P,L)][1][max(R[(P,L)][1])]['E'] for P in (0,1)]
                print('   L=%d E_odd-E_even=%+.3e  L*gap/t2=%+.3f'%(L,e[1]-e[0],L*(e[1]-e[0])*2*float(re.match(r'[a-z]+([\d.]+)',key).group(1)) if re.match(r'[a-z]+([\d.]+)',key) else np.nan))
if __name__=='__main__': main(sys.argv[1],sys.argv[2:])
