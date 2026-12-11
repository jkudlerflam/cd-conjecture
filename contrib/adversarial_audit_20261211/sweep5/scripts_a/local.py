import sys, itertools, numpy as np
D7=dict(d=7,l=6,nd=3,rd=9,W=['000001','010001','011001','100001','101001','110001','111001'])
D8=dict(d=8,l=7,nd=3,rd=10,W=['0000001','0010001','0100001','0110001','1000001','1010001','1100001','1110001'])
Dz={'d7':D7,'d8':D8}[sys.argv[1]]; rp=int(sys.argv[2])
d,l,nd,rd,W=Dz['d'],Dz['l'],Dz['nd'],Dz['rd'],Dz['W']
def code(s): return sum(int(c)<<k for k,c in enumerate(s))
F=set()
for seq in itertools.product(range(d),repeat=(rp+l-1)//l+2):
    s=''.join(W[a] for a in seq)
    for p in range(l): F.add(s[p:p+rp])
flut=np.zeros(1<<rp,bool)
for f in F: flut[code(f)]=True
gl=np.zeros(1<<rd,bool); gcodes=[]
for a in range(d):
    for b in range(d): c=code(W[a]+W[b][:nd]); gl[c]=True; gcodes.append(c)
M=rd+2*(rp-1); c0=rp-1
x=np.arange(1<<M,dtype=np.int64)
good=np.ones(len(x),bool)
for j in range(M-rp+1): good&=flut[(x>>j)&((1<<rp)-1)]
fire=good&gl[(x>>c0)&((1<<rd)-1)]
xs=x[fire]; print('strings all-good',good.sum(),'firing',len(xs))
viol=0
clear=xs&~(((1<<rd)-1)<<c0)
for gc in gcodes:
    t=clear|(gc<<c0); g2=np.ones(len(t),bool)
    for j in range(M-rp+1): g2&=flut[(t>>j)&((1<<rp)-1)]
    viol+=(~g2).sum()
print('LOCAL violations',viol)
# also check converse: from F_i=0 firing strings, no rewrite yields all-good (symmetry)
fire0=(~good)&gl[(x>>c0)&((1<<rd)-1)]
xs=x[fire0]; clear=xs&~(((1<<rd)-1)<<c0); v2=0
for gc in gcodes:
    t=clear|(gc<<c0); g2=np.ones(len(t),bool)
    for j in range(M-rp+1): g2&=flut[(t>>j)&((1<<rp)-1)]
    v2+=g2.sum()
print('F=0 -> F=1 transitions',v2)
