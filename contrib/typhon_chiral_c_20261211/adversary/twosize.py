"""Two-size estimator using all cuts: S_2L(2x) - S_L(x) = (c/6) ln2 for every x (CFT, open chain).
Reports 6/ln2 * mean over x in [aL,(1-a)L] of the control-subtracted and raw-dS differences,
plus the midpoint-only and +-k-cell-averaged midpoint versions."""
import json,glob,os,math
ROOT=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','..','runs','typhon')
def load(pat):
    f=glob.glob(os.path.join(ROOT,f'chiralc-{pat}-v2-*','results','*.jsonl'))[0]
    return {(r['lam'],r['chi']):r for r in [json.loads(l) for l in open(f)][1:]}
K=6/math.log(2)
mem={'n2e4':('L96','L192'),'n2e6':('L96','L192'),'n3e9':('L64','L128'),'n3e10':('L64','L128')}
for m,(pa,pb) in mem.items():
    A=load(f'{m}_{pa}');B=load(f'{m}_{pb}')
    L=A[(0.0,64)]['L']
    lams=sorted({k[0] for k in A})
    for lam in lams:
        row=[]
        for ca,cb in ((256,384),(128,256),(256,256)):
            sa=A[(lam,ca)]['S_cells'];sb=B[(lam,cb)]['S_cells']
            za=A[(0.0,ca)]['S_cells'];zb=B[(0.0,cb)]['S_cells']
            # S_cells index i = cut after cell i+1
            def sub(x,s,z): return s[x-1]-z[x-1]
            res=[]
            for a in (0.25,0.1):
                xs=[x for x in range(1,L) if a*L<=x<=(1-a)*L]
                v=sum(sub(2*x,sb,zb)-sub(x,sa,za) for x in xs)/len(xs)
                res.append(K*v)
            mid=K*(sub(L,sb,zb)-sub(L//2,sa,za))
            k=3;av=K*(sum(sub(L+2*j,sb,zb) for j in range(-k,k+1))/(2*k+1)-sum(sub(L//2+j,sa,za) for j in range(-k,k+1))/(2*k+1))
            row.append(f'({ca},{cb}) mid {mid:+.2f} avg±3 {av:+.2f} allx[.25] {res[0]:+.2f} allx[.1] {res[1]:+.2f}')
        print(m,lam,' | '.join(row))
