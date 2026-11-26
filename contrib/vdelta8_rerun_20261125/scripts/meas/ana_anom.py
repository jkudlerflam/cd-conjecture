"""R4(r) = |pi harmonic of A2| / |pi harmonic of N2| for centred pairs, connected (one-point products subtracted) and raw,
and R1(r) = rms|A1| / rms|N1|, from anom4.py files.
A2(i,j) = <D_i D_j>, N2(i,j) = <D_i^dag D_j>, D_j = sp_j sp_{j+d} (removes two particles).  If particle number is emergent,
A2 has no long-distance part; if a charge-four term locks the charge phase, |A2| -> |N2|.
usage: python ana_anom.py m/x_anom.json ..."""
import json,sys,numpy as np
SS=(4,8,16,32,64,128)
def load(fn):
    r=json.load(open(fn)); L=r['L']
    one={int(d):{j:a+1j*b for j,a,b in v} for d,v in r['one'].items()}
    return r,L,one
def ratio(r,L,one,d,s,conn=True):
    w=4 if s<=4 else 6 if s==8 else 8
    va=[];vn=[]
    for a in range(4):
        i=L//2-s-a; k='%d_%d'%(d,i)
        if k not in r['N2'] or i not in one[d]: continue
        N={j:x+1j*y for j,x,y in r['N2'][k]}; A={j:x+1j*y for j,x,y in r['A2'][k]}
        js=[j for j in N if abs((j-i)-2*s)<=w and j in one[d]]
        if len(js)<2*w+1: continue
        wt=np.array([0.5 if abs((j-i)-2*s)==w else 1.0 for j in js])
        cn=[N[j]-(np.conj(one[d][i])*one[d][j] if conn else 0) for j in js]
        ca=[A[j]-(one[d][i]*one[d][j] if conn else 0) for j in js]
        vn.append(np.sum(wt*np.array(cn)*(-1.0)**(np.array(js)-i))/wt.sum()); va.append(np.sum(wt*np.array(ca)*(-1.0)**(np.array(js)+i))/wt.sum())
    if not vn: return None
    return abs(np.mean(vn)),abs(np.mean(va))
def table(fn):
    r,L,one=load(fn); out={}
    for d in r['ds']:
        for s in SS:
            x=ratio(r,L,one,d,s); y=ratio(r,L,one,d,s,conn=False)
            if x: out[(d,2*s)]=(x[0],x[1],x[1]/x[0],y[1]/y[0])
    return L,r.get('chi'),out,one
if __name__=='__main__':
    for fn in sys.argv[1:]:
        L,chi,out,one=table(fn)
        print('== %s L=%d chi=%s'%(fn.split('/')[-1],L,chi))
        for d in (2,3):
            print('  d=%d '%d+' | '.join('r=%d N2=%.2e A2=%.2e R4=%.3f (raw %.3f)'%(rr,*out[(dd,rr)]) for (dd,rr) in sorted(out) if dd==d))
        for d in (2,3):
            js=np.array(sorted(one[d])); f=np.array([one[d][j] for j in js]); sel=(js+d/2>=3*L/8)&(js+d/2<=5*L/8)
            A=np.stack([np.ones(sel.sum()),(-1.0)**js[sel]],1).astype(complex); x=np.linalg.lstsq(A,f[sel],rcond=None)[0]
            print('  one-point <sp_j sp_j+%d>, central quarter: uniform %.2e, staggered %.3e'%(d,abs(x[0]),abs(x[1])))
