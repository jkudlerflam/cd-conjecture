"""Default jets (resonant_liquids higher_jets convention, alpha=beta=tau=0, mu6=0):
energy-dependent Hermitian effective Hamiltonian on P4 to order 9 for several L,
two-particle matrix elements classified, coefficients rationalised; aliasing by L comparison."""
import sys, json, time
import numpy as np
from fractions import Fraction
from micro import default_jets
from effective import heff
from classify import table, kind, bits, mi

def fr(z):
    s=str(Fraction(z.real).limit_denominator(3000))
    if abs(z.imag)>1e-9: s+='+i*'+str(Fraction(z.imag).limit_denominator(3000))
    return s

q=int(sys.argv[1]); m=4 if q==1 else 3
Ls=[int(x) for x in sys.argv[2].split(',')]; order=int(sys.argv[3])
out={'q':q,'m':m,'order':order,'runs':[]}
for L in Ls:
    t0=time.time()
    w,h,A,B,info=heff(L,default_jets(q),order,check_quadratic=(L<=14))
    run={'L':L,'P4_dim':len(w),'info':{k:v for k,v in info.items()},'orders':{}}
    nn=np.array([bin(int(s)).count('1') for s in w]); pos={int(s):i for i,s in enumerate(w)}
    for j,M in enumerate(h):
        o=6+j; rec={}
        T=table(w,M,L)
        for key,amps in sorted(T.items()):
            kd=kind(key,m)
            if kd=='diagonal': continue
            a=np.array(amps)
            rec.setdefault(kd,[]).append({'g_d1_d2':list(key),'amp':fr(a.mean()),'float':[a.mean().real,a.mean().imag],'translate_spread':float(np.ptp(np.abs(a)))})
        # one-body hops in N=1 sector
        i0=pos[1]
        rec['N1_hops']={str(mi(bits(w[r],L)[0],L)):fr(M[r,i0]) for r in np.flatnonzero(nn==1) if abs(M[r,i0])>1e-9}
        blocks={}
        for a_ in range(0,nn.max()+1):
            for b_ in range(0,nn.max()+1):
                if a_!=b_:
                    v=float(np.abs(M[np.ix_(nn==a_,nn==b_)]).max(initial=0))
                    if v>1e-9: blocks[f'{a_}<-{b_}']=v
        rec['number_changing_blocks']=blocks
        run['orders'][o]=rec
    run['seconds']=time.time()-t0
    out['runs'].append(run)
    print('done',L,run['seconds'],flush=True)
json.dump(out,open(f'default_q{q}_order{order}.json','w'),indent=1,default=str)
