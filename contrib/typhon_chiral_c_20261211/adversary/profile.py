import json,glob,os,math
ROOT=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','..','runs','typhon')
def load(pat):
    f=glob.glob(os.path.join(ROOT,f'chiralc-{pat}-v2-*','results','*.jsonl'))[0]
    return {(r['lam'],r['chi']):r for r in [json.loads(l) for l in open(f)][1:]}
LN2=math.log(2)
for m,(a,b) in {'n2e4':('L96','L192'),'n2e6':('L96','L192'),'n3e9':('L64','L128'),'n3e10':('L64','L128')}.items():
    A=load(f'{m}_{a}');B=load(f'{m}_{b}')
    fa=A[(0.0,64)]['S_free_mid'];fb=B[(0.0,64)]['S_free_mid']
    print(m,'free-ladder midpoint c_2L estimator =',round(6*(fb-fa)/LN2,3),'(should be F)')
def lsq(xs,ys):
    n=len(xs);mx=sum(xs)/n;my=sum(ys)/n
    return sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sum((x-mx)**2 for x in xs)
for m,pats,lam,chis in [('n2e4',('L96','L192'),0.3,(256,384)),('n2e4',('L96','L192'),1.0,(256,384)),('n2e4',('L96','L192'),0.01,(256,384)),('n2e6',('L96','L192'),0.03,(256,384))]:
    for p,chi in zip(pats,chis):
        R=load(f'{m}_{p}');L=R[(0.0,64)]['L']
        s=R[(lam,chi)]['S_cells'];z=R[(0.0,chi)]['S_cells']
        d=[s[i]-z[i] for i in range(len(s))]
        xs=list(range(1,L));ch=[math.log(2*L/math.pi*math.sin(math.pi*x/L)) for x in xs]
        out=[]
        for w in (0.1,0.2,0.3):
            for par in (0,1):
                idx=[i for i,x in enumerate(xs) if w*L<=x<=(1-w)*L and x%2==par]
                out.append(f'w{w}p{par}:{6*lsq([ch[i] for i in idx],[d[i] for i in idx]):+.2f}')
        mid=L//2
        print(m,p,lam,chi,'sub slope*6 by window/parity',' '.join(out),'| d around mid',[round(d[i-1],3) for i in range(mid-3,mid+4)])
