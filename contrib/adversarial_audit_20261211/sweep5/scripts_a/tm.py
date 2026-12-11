# exact min over ring strings of length L of  kappa*P - nfire  (classical lower-bound model, h' -> -Delta on firing gates)
# restricted to illegal strings (P>=1); compare with legal -L/l.  State: last S=rd-1 bits.
import sys, itertools, numpy as np
D7=dict(d=7,l=6,nd=3,rd=9,rp=7,W=['000001','010001','011001','100001','101001','110001','111001'])
D8=dict(d=8,l=7,nd=3,rd=10,rp=8,W=['0000001','0010001','0100001','0110001','1000001','1010001','1100001','1110001'])
Dz={'d7':D7,'d8':D8}[sys.argv[1]]; d,l,nd,rd,rp,W=Dz['d'],Dz['l'],Dz['nd'],Dz['rd'],Dz['rp'],Dz['W']
kappas=[float(k) for k in sys.argv[2].split(',')]; Ls=range(int(sys.argv[3]),int(sys.argv[4])+1)
def code(s): return sum(int(c)<<k for k,c in enumerate(s))
F=set()
for seq in itertools.product(range(d),repeat=(rp+l-1)//l+2):
    s=''.join(W[a] for a in seq)
    for p in range(l): F.add(s[p:p+rp])
Fs=F; Gs=set(W[a]+W[b][:nd] for a in range(d) for b in range(d))
S=rd-1; ns=1<<S
# state string = last S bits as str; edge append c: new window rd = state+c (gate ending here), penalty window = last rp of it
states=[format(i,'0%db'%S) for i in range(ns)]
idx={s:i for i,s in enumerate(states)}
nxt=np.zeros((ns,2),int); bad=np.zeros((ns,2),int); fire=np.zeros((ns,2),int)
for i,s in enumerate(states):
    for c in (0,1):
        w=s+str(c); nxt[i,c]=idx[w[1:]]; bad[i,c]=(w[-rp:] not in Fs); fire[i,c]=(w in Gs)
INF=1e18
for kap in kappas:
    cost=kap*bad-fire
    for L in Ls:
        best=INF
        # min-plus closed walks of length L with flag(any bad); run from every start state (vectorised over starts)
        A=np.full((ns,ns,2),INF); A[np.arange(ns),np.arange(ns),0]=0  # [start,cur,flag]
        tc=np.array([int(states[t][-1]) for t in range(ns)])
        p0=np.array([idx['0'+states[t][:-1]] for t in range(ns)]); p1=np.array([idx['1'+states[t][:-1]] for t in range(ns)])
        for step in range(L):
            B=np.full_like(A,INF)
            for p in (p0,p1):
                cst=cost[p,tc]; bd=bad[p,tc]
                for f in (0,1):
                    val=A[:,p,f]+cst[None,:]
                    # flag new = max(f,bd)
                    nf1=(bd==1)|(f==1)
                    B[:,:,1]=np.where(nf1[None,:],np.minimum(B[:,:,1],val),B[:,:,1])
                    B[:,:,0]=np.where(~nf1[None,:],np.minimum(B[:,:,0],val),B[:,:,0])
            A=B
        best=min(A[i,i,1] for i in range(ns))
        ref=-(L//l) if L%l==0 else -(L//l-1)
        print(sys.argv[1],'kappa',kap,'L',L,'l|L',L%l==0,'min_illegal(kP-nfire)-ref',best-ref,'proof bound',kap-4,flush=True)
