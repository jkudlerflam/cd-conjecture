"""Position dependence of R4 at fixed separation r: pairs (i, i + r) from every stored reference row i, grouped by the pair
centre c = i + r/2 + d/2.  Ends-only pinning (Dirichlet charge phase) predicts R4 = F^(-eta), F = sin(pi(x+y)/2L)/sin(pi r/2L),
which rises as the pair moves toward an end; bulk locking predicts no dependence on c.  pi harmonic over a window |dr| <= w."""
import json,sys,numpy as np
def run(fn,eta):
    r=json.load(open(fn)); L=r['L']
    one={int(d):{j:a+1j*b for j,a,b in v} for d,v in r['one'].items()}
    print('== %s L=%d (Dirichlet ratio uses eta=%.2f)'%(fn.split('/')[-1],L,eta))
    for d in (2,3):
        for r0 in (8,16,32):
            w=4 if r0<=8 else 6 if r0==16 else 8
            rows=[]
            for k in r['N2']:
                dd,i=map(int,k.split('_'))
                if dd!=d or i not in one[d]: continue
                N={j:x+1j*y for j,x,y in r['N2'][k]}; A={j:x+1j*y for j,x,y in r['A2'][k]}
                js=[j for j in N if abs((j-i)-r0)<=w and j in one[d]]
                if len(js)<2*w+1: continue
                wt=np.array([0.5 if abs((j-i)-r0)==w else 1. for j in js]); js=np.array(js)
                cn=np.array([N[j]-np.conj(one[d][i])*one[d][j] for j in js]); ca=np.array([A[j]-one[d][i]*one[d][j] for j in js])
                vn=np.sum(wt*cn*(-1.)**(js-i))/wt.sum(); va=np.sum(wt*ca*(-1.)**(js+i))/wt.sum()
                c=i+r0/2+d/2
                x=i+1+d/2; y=x+r0
                F=np.sin(np.pi*(x+y)/(2*(L+1)))/np.sin(np.pi*r0/(2*(L+1)))
                rows.append((c,abs(va)/abs(vn),F**(-eta)))
            rows.sort()
            # group by centre: within 8 sites
            out=[]; 
            for c,R,D in rows:
                if out and abs(out[-1][0][-1]-c)<6: out[-1][0].append(c); out[-1][1].append(R); out[-1][2].append(D)
                else: out.append(([c],[R],[D]))
            print('  d=%d r=%d: '%(d,r0)+' | '.join('c=%.0f (dist %.0f) R4=%.3f [ends-only %.3f]'%(np.mean(a),min(np.mean(a),L-np.mean(a)),np.mean(b),np.mean(e)) for a,b,e in out))
run('m/f8_L256_P0_anom.json',0.41); run('m/f8_L256_P1_snap_anom.json',0.39); run('m/f8_L128_P0_anom.json',0.585); run('m/f8_L128_P1_anom.json',0.58); run('m/a40_L128_P0_chi384_anom.json',0.63)
