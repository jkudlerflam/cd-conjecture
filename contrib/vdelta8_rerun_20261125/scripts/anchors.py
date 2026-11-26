"""Central-quarter c on committed C190 anchors (V/Delta = 40, 80, controls)."""
import os,json,glob,numpy as np
from ana import *
R='../cd-conjecture/codex/work_C190/'
def get(key,L,P,dirs=('gpu/typhon_out/outX1024','gpu/typhon_out/outG','typhon_out/outB')):
    for d in dirs:
        fs=sorted(glob.glob(R+d+'/%s_L%d_P%d_*.json'%(key,L,P)))
        for f in fs:
            j=json.load(open(f))
            if 'S' in j: return f,j
    return None,None
for key in ('xx1','xx2','sym40_n316','sym40_n18','p153c','p153_n316','rat_n316','sym80_n316'):
    for P in (0,1):
        row=[]
        for L in (64,128,256):
            f,j=get(key,L,P)
            if j is None: continue
            S=np.array(j['S']); a,x=sbar(S,L); row.append((L,a,x,j['hist'][-1]['chi'],np.mean(j['meas']['dens'][L//4:3*L//4]) ))
        s=' '.join('L=%d chi=%d n=%.4f Sbar=%.5f;'%(r[0],r[3],r[4],r[1]) for r in row)
        c=' '.join('c(%d-%d)=%.3f'%(row[i][0],row[i+1][0],(row[i+1][1]-row[i][1])/(row[i+1][2]-row[i][2])) for i in range(len(row)-1))
        print(key,P,s,c)
