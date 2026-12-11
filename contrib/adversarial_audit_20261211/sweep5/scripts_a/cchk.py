# independent brute-force of C, PHASE, LOCAL
import sys, itertools, numpy as np
D7=dict(d=7,l=6,nd=3,rd=9,W=['000001','010001','011001','100001','101001','110001','111001'])
D8=dict(d=8,l=7,nd=3,rd=10,W=['0000001','0010001','0100001','0110001','1000001','1010001','1100001','1110001'])
Dz={'d7':D7,'d8':D8}[sys.argv[1]]; rp=int(sys.argv[2])
d,l,nd,rd,W=Dz['d'],Dz['l'],Dz['nd'],Dz['rd'],Dz['W']
def code(s): return sum(int(c)<<k for k,c in enumerate(s))
ph={}
for seq in itertools.product(range(d),repeat=(rp+l-1)//l+2):
    s=''.join(W[a] for a in seq)
    for p in range(l): ph.setdefault(s[p:p+rp],set()).add(p)
F=set(ph); print('nF',len(F),'unique phase',all(len(v)==1 for v in ph.values()))
flut=np.zeros(1<<rp,bool)
for f in F: flut[code(f)]=True
glut=np.zeros(1<<rd,bool)
for a in range(d):
    for b in range(d): glut[code(W[a]+W[b][:nd])]=True
# PHASE consistency
ok=True
for f in F:
    for c in '01':
        g=f[1:]+c
        if g in F and (min(ph[f])+1)%l!=min(ph[g]): ok=False
print('phase consistent',ok)
# C: strings length T=rp+2(rd-1), bad window at offset rd-1
T=rp+2*(rd-1); C=0; Call=0; hist={}
chunk=1<<22
for st in range(0,1<<T,chunk):
    x=np.arange(st,min(st+chunk,1<<T),dtype=np.int64)
    cnt=np.zeros(len(x),np.int32)
    for i in range(rd+rp-1): cnt+=glut[(x>>i)&((1<<rd)-1)]
    bad=~flut[(x>>(rd-1))&((1<<rp)-1)]
    Call=max(Call,cnt.max()); 
    if bad.any(): C=max(C,cnt[bad].max())
print('C(bad window)',C,'C(any)',Call)
# max ratio n_near/P on longer strings: sliding check of 2 bad windows? report
