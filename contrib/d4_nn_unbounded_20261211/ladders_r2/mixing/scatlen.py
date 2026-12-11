"""Two-body effective scattering lengths a (physical sites) from ring energies, leading ladder model.
E2 + 2 tau = 4 t (1 - cos(m k)), cot(k L/2) = -k a  (zero total momentum, even channel)."""
import sys, numpy as np
from effmodel_contacts import *
def a_of(E,L,m,t):
    k=np.arccos(1-E/(4*t))/m
    return -1/(k*np.tan(k*L/2))
if __name__=='__main__':
    q=int(sys.argv[1]); m=LD.parameters(q)['m']; t=LD.parameters(q)['t']
    import json
    pars=json.loads(sys.argv[2]); Ls=[int(x) for x in sys.argv[3].split(',')]
    p={k:v*t for k,v in pars.items()}
    for L in Ls:
        legs=legdata(L,q,2)
        out=[]
        for c in cyclic_reps(2,m):
            E=lowest(build(L,q,c,p,legs)[1])[0]+2*p.get('tau',0)
            out.append(f'{"".join(map(str,c))}: E*L^2/t={E*L*L/t:8.2f} a={a_of(E,L,m,t) if E>0 else float("nan"):8.3f}')
        print(L,pars,' | '.join(out),flush=True)
