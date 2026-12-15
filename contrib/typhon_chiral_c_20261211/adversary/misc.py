import json,glob,os,math
ROOT=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','..','runs','typhon')
K=6/math.log(2)
tot=cap=0
rows={}
for f in glob.glob(os.path.join(ROOT,'chiralc-*-v2-*','results','*.jsonl')):
    for l in list(open(f))[1:]:
        r=json.loads(l); tot+=1; cap+=r['sweeps']>=31; rows[(r['tag'],r['L'],r['lam'],r['chi'])]=r
print('stages',tot,'at sweep cap',cap)
# raw-S (no S_free) all-x two-size for n2e4 lam=1 and n3e10 lam=0.3, and controls
for t,L,lam,ca,cb in [('n2e4',96,1.0,256,384),('n2e4',96,0.0,256,384),('n2e4',96,0.3,256,384),('n3e10',64,0.3,256,384),('n2e6',96,0.0,256,384)]:
    sa=rows[(t,L,lam,ca)]['S_cells'];sb=rows[(t,2*L,lam,cb)]['S_cells']
    xs=[x for x in range(1,L) if 0.25*L<=x<=0.75*L]
    v=K*sum(sb[2*x-1]-sa[x-1] for x in xs)/len(xs); m=K*(sb[L-1]-sa[L//2-1])
    print(t,lam,'raw-S c_2L midpoint %.2f allx %.2f'%(m,v))
# own convergence of the lam>0 rows near lam_HF at 2L
for k in [('n2e4',192,0.01),('n2e6',192,0.01),('n2e6',192,0.03),('n3e9',128,0.005),('n3e10',128,0.0025)]:
    a=rows[k+(256,)];b=rows[k+(384,)]
    print(k,'dc %.2f->%.2f  dS_mid %.3f  trunc %.1e'%(a['dc'],b['dc'],b['S_mid']-a['S_mid'],b['trunc_err']))
