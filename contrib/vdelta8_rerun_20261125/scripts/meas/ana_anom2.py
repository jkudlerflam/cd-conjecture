"""R4 at centred separations r = 8, 16, 32, 64 with and without the one-point subtraction, demodulated at pi and at the
measured pair momentum Q, plus the pair momentum itself and the one-point amplitudes.  Input: anom4.py files.
Pair momentum: N2c(i, i+r) averaged over the reference rows, times exp(-i pi r), binomial-smoothed (4 passes, as C193),
phase unwrapped and fitted linearly on 6 <= r <= L/2: Q = pi + slope.  For A2 the same is done in the centre coordinate:
A2c(i, j) exp(-i pi (i+j)) along each row (fixed i), slope in j -> dA.
R4 'rows': per reference row, |sum_w A2 e^{-i phase}| / |sum_w N2 e^{-i phase}| over the window, then the mean over the four
rows of the centred set; R4 'avg': complex averages over the four rows first (the README/ana_anom.py definition).
usage: python ana_anom2.py file_anom.json ..."""
import json,sys,numpy as np
def sm(h,n=4):
    for _ in range(n): h=np.convolve(h,[.25,.5,.25],mode='same')
    return h
def load(fn):
    r=json.load(open(fn)); L=r['L']
    one={int(d):{j:a+1j*b for j,a,b in v} for d,v in r['one'].items()}
    rows={}
    for nm in ('N2','A2'):
        for k,v in r[nm].items():
            d,i=map(int,k.split('_')); rows.setdefault((d,i),{})[nm]={j:a+1j*b for j,a,b in v}
    return r,L,one,rows
def momenta(L,one,rows,d):
    refs=sorted(i for (dd,i) in rows if dd==d)
    rmax=L//2; acc=np.zeros(rmax+1,complex); cnt=np.zeros(rmax+1)
    dA=[]
    for i in refs:
        N=rows[(d,i)]['N2']; A=rows[(d,i)]['A2']
        for j,v in N.items():
            rr=j-i
            if rr<=rmax and j in one[d]:
                acc[rr]+=v-np.conj(one[d][i])*one[d][j]; cnt[rr]+=1
        js=np.array(sorted(j for j in A if j in one[d] and 6<=j-i<=rmax))
        if len(js)>20:
            a=np.array([A[j]-one[d][i]*one[d][j] for j in js])*np.exp(-1j*np.pi*(js+i))
            ph=np.unwrap(np.angle(sm(a))); s=slice(4,-4)
            dA.append(np.polyfit(js[s],ph[s],1)[0])
    rs=np.arange(rmax+1); ok=cnt>0; v=np.where(ok,acc/np.maximum(cnt,1),0)
    rr=rs[ok]; vv=v[ok]*np.exp(-1j*np.pi*rr); h=sm(vv); s=(rr>=6)&(rr<=rmax-4)
    dN=np.polyfit(rr[s],np.unwrap(np.angle(h[s])),1)[0]
    return dN,(np.median(dA) if dA else np.nan)
def r4(L,one,rows,d,s,dN,dA,sub,mode):
    w=4 if s<=4 else 6 if s==8 else 8; VA=[];VN=[];per=[]
    for a in range(4):
        i=L//2-s-a
        if (d,i) not in rows or i not in one[d]: continue
        N=rows[(d,i)]['N2']; A=rows[(d,i)]['A2']
        js=np.array([j for j in N if abs((j-i)-2*s)<=w and j in one[d]])
        if len(js)<2*w+1: continue
        wt=np.where(np.abs(js-i-2*s)==w,0.5,1.0)
        n=np.array([N[j]-(np.conj(one[d][i])*one[d][j] if sub else 0) for j in js])
        an=np.array([A[j]-(one[d][i]*one[d][j] if sub else 0) for j in js])
        qn=np.pi+(dN if mode=='Q' else 0); qa=(dA if mode=='Q' else 0)
        vn=np.sum(wt*n*np.exp(-1j*qn*(js-i)))/wt.sum(); va=np.sum(wt*an*np.exp(-1j*(np.pi*(js+i)+qa*js)))/wt.sum()
        VN.append(vn); VA.append(va); per.append(abs(va)/abs(vn))
    if not VN: return None
    return abs(np.mean(VA))/abs(np.mean(VN)), np.mean(per), abs(np.mean(VN))
for fn in sys.argv[1:]:
    r,L,one,rows=load(fn); print('== %s L=%d chi=%s'%(fn.split('/')[-1],L,r.get('chi')))
    for d in (2,3):
        dN,dA=momenta(L,one,rows,d)
        print('  d=%d  pair momentum from N2: Q - pi = %+.4f ; slope of A2 phase in j: %+.4f'%(d,dN,dA))
        for sub in (True,False):
            for mode in ('pi','Q'):
                o=[]
                for s in (4,8,16,32):
                    x=r4(L,one,rows,d,s,dN,dA,sub,mode)
                    if x: o.append('r=%d %.3f(rows %.3f)'%(2*s,x[0],x[1]))
                print('    %-13s demod %-2s: '%('connected' if sub else 'no subtraction',mode)+'  '.join(o))
        js=np.array(sorted(one[d])); f=np.array([one[d][j] for j in js]); sel=(js+d/2>=3*L/8)&(js+d/2<=5*L/8)
        for q,lab in ((np.pi,'pi'),(np.pi+dN,'Q')):
            if abs(q-np.pi)<1e-6:
                Amat=np.stack([np.ones(sel.sum()),(-1.0)**js[sel]],1).astype(complex); x=np.linalg.lstsq(Amat,f[sel],rcond=None)[0]
                print('    one-point <D_j>, central quarter, fit c0 + c1 (-1)^j: |c0|=%.2e |c1|=%.3e'%(abs(x[0]),abs(x[1])))
            else:
                Amat=np.stack([np.ones(sel.sum()),np.exp(1j*q*js[sel]),np.exp(-1j*q*js[sel])],1)
                x=np.linalg.lstsq(Amat,f[sel],rcond=None)[0]
                print('    one-point <D_j>, central quarter, fit c0 + c+ e^{iQj} + c- e^{-iQj}: |c0|=%.2e |c+|=%.3e |c-|=%.3e'%(abs(x[0]),abs(x[1]),abs(x[2])))
            if lab=='pi' and abs(dN)<1e-6: break
