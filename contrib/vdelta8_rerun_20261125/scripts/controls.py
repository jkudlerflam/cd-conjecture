"""Controls through the central-quarter estimator: C190 DMRG states (committed JSON, same solver) and exact free-fermion entropies."""
import json,glob,sys,numpy as np
sys.path.insert(0,'../cd-conjecture/codex/work_C190')
from analyze190 import ff_entropies
from ana import sbar
R='../cd-conjecture/codex/work_C190/'
def get(key,L):
    best=None
    for d in ('gpu/typhon_out/outX1024','gpu/typhon_out/outG','typhon_out/outB'):
        for f in sorted(glob.glob(R+d+'/%s_L%d_P*_*.json'%(key,L))):
            j=json.load(open(f))
            if 'S' in j and (best is None or j['hist'][-1]['chi']>best[1]['hist'][-1]['chi']): best=(f,j)
    return best
for key,legs in (('xx1',1),('xx2',2)):
    rows=[]
    for L in (64,128,256):
        b=get(key,L)
        if b is None: continue
        f,j=b; mu=j['cfg']['mu']; S=np.array(j['S']); Se=ff_entropies(L,mu,legs)
        a,x=sbar(S,L); e,_=sbar(Se,L)
        rows.append((L,a,e,x,j['hist'][-1]['chi'],j['cfg']['P']))
        print('%s L=%d P=%d chi=%d mu=%.4f Sbar(DMRG)=%.5f Sbar(exact)=%.5f diff=%.1e'%(key,L,j['cfg']['P'],j['hist'][-1]['chi'],mu,a,e,a-e))
    for r1,r2 in zip(rows[:-1],rows[1:]):
        print('   c(%d-%d) DMRG=%.3f exact=%.3f'%(r1[0],r2[0],(r2[1]-r1[1])/(r2[3]-r1[3]),(r2[2]-r1[2])/(r2[3]-r1[3])))
