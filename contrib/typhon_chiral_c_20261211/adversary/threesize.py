"""n2e4 lam=0.3 vs control at L=96,144,192: subtracted midpoint and +-3-cell-averaged deltaS
against ln L. Slope*6 = Delta c. Uses the adversary L=144 run plus the v2 runs."""
import json,glob,os,math,sys
ROOT=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','..','runs','typhon')
R={}
for pat in ['chiralc-n2e4_L96-v2-*','chiralc-n2e4_L192-v2-*','chiralc-adv-n2e4_L144-*']:
    for f in glob.glob(os.path.join(ROOT,pat,'results','*.jsonl')):
        for l in list(open(f))[1:]:
            r=json.loads(l); R[(r['L'],r['lam'],r['chi'])]=r
for chi in (128,256,384):
    pts=[]
    for L in (96,144,192):
        c=chi if (L,0.3,chi) in R else None
        if c is None: continue
        s=R[(L,0.3,c)]['S_cells'];z=R[(L,0.0,c)]['S_cells'];m=L//2
        mid=s[m-1]-z[m-1]; av=sum(s[m-1+j]-z[m-1+j] for j in range(-3,4))/7
        pts.append((L,mid,av,R[(L,0.3,c)]['E'],R[(L,0.3,c)]['leg_density']))
    print('chi',chi,[(L,round(a,4),round(b,4),[round(x,3) for x in d]) for L,a,b,e,d in pts])
    for i in range(len(pts)):
        for j in range(i+1,len(pts)):
            (L1,a1,b1,*_),(L2,a2,b2,*_)=pts[i],pts[j]
            k=6/math.log(L2/L1)
            print(f'   Dc({L1}->{L2}) mid {k*(a2-a1):+.2f} avg±3 {k*(b2-b1):+.2f}')
for k,v in sorted(R.items()):
    if k[0]==144: print(k,'E',v['E'],'dc',round(v['dc'],3),'trunc',v['trunc_err'],'sw',v['sweeps'],'dS_mid',round(v['dS_mid'],4))
