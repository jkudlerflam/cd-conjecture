"""Quadratures of the pair field in the staggered gauge, where the Hamiltonian and the state are real and time reversal is
complex conjugation.  D_g = sp_j sp_{j+d} (real matrix);  A = (D_g + D_g^dag)/2 is time-reversal even, B = (D_g - D_g^dag)/2i odd.
<A_i A_j> = Re(N2_g + A2_g)/2, <B_i B_j> = Re(N2_g - A2_g)/2 (real state).  Connected, centred pairs, rms over the window."""
import json,sys,numpy as np
sys.path.insert(0,'lib'); import z2dmrg as Z
for fn in sys.argv[1:]:
    r=json.load(open(fn)); L=r['L']; g=Z.gauge_phases(L,'stag')
    one={int(d):{j:(a+1j*b)/(g[j]*g[j+int(d)]) for j,a,b in v} for d,v in r['one'].items()}
    print('==',fn.split('/')[-1])
    for d in r['ds']:
        out=[]
        for s in (4,8,16,32,64):
            w=4 if s<=4 else 6 if s==8 else 8; CA=[];CB=[]
            for a in range(4):
                i=L//2-s-a; k='%d_%d'%(d,i)
                if k not in r['N2']: continue
                for (j,x,y),(j2,u,v) in zip(r['N2'][k],r['A2'][k]):
                    if abs((j-i)-2*s)>w or j not in one[d]: continue
                    Ng=(x+1j*y)/(np.conj(g[i])*np.conj(g[i+d])*g[j]*g[j+d]) - np.conj(one[d][i])*one[d][j]
                    Ag=(u+1j*v)/(g[i]*g[i+d]*g[j]*g[j+d]) - one[d][i]*one[d][j]
                    CA.append(np.real(Ng+Ag)/2); CB.append(np.real(Ng-Ag)/2)
            if CA: out.append('r=%d <AA>=%+.2e <BB>=%+.2e'%(2*s,np.sqrt(np.mean(np.square(CA))),np.sqrt(np.mean(np.square(CB)))))
        print('  d=%d '%d+' | '.join(out))
