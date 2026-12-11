import sys, time, numpy as np
sys.path.insert(0,'/home/user/cd-conjecture/contrib/adversarial_audit_20261211/sweep6/scripts_b')
from core import *
L=int(sys.argv[1]); N=int(sys.argv[2]); name=sys.argv[3]
GS={'swap02':(1,[(5,1.0,0,6,[0,6],[0,3]),(5,1.0,-2,4,[-2,4],[0,3])]),
    'heavyR8':(1,[(3,1.0,-2,5,[0,5],[-2,-1,0,1,2]),(3,1.0,-3,4,[-2,-1,0,1,2],[-3,4])]),
    'direct8':(3,[(6,1.0,0,7,[1,6],[0,7])])}
q,js=GS[name]; m=4 if q==1 else 3
t=time.time()
H0=Hdefault(L,q,N); a=nested(H0)
H1=[h.copy() for h in H0]
for (k,amp,lo,hi,i,o) in js: H1[k]=(H1[k]+pat(L,amp,lo,hi,i,o)).tocsr()
b=nested(H1)
print(name,'L',L,'same P4',np.array_equal(a['P4'],b['P4']),'S1 %.1e K3 %.1e F4 %.1e F5 %.1e'%(b['S1'],b['K3'],abs(b['F'][0]).max(),abs(b['F'][1]).max()),flush=True)
w=a['P4']; nw=np.array([bin(int(x)).count('1') for x in w])
for k in range(2,len(b['F'])):
    D=b['F'][k]-a['F'][k]
    print(' order',k+4,'change classes',classify(w,D,L,m))
    # one-particle sector: hop distances
    i1=np.flatnonzero(nw==1); pos=np.array([int(np.log2(int(w[i]))) for i in i1])
    sub=D[np.ix_(i1,i1)]; i0=np.argmin(pos)
    row={}
    for j in range(len(i1)):
        dd=(pos[j]-pos[i0])%L; dd=min(dd,L-dd)
        if abs(sub[i0,j])>1e-9: row[int(dd)]=round(float(sub[i0,j].real),4)+(1j*round(float(sub[i0,j].imag),4) if abs(sub[i0,j].imag)>1e-9 else 0)
    print('   N=1 hops from site',pos[i0],'by distance:',row)
    # N=2 parent-word exchange check
print('time',round(time.time()-t,1))
D=b['F'][3]-a['F'][3]
def occ(x): return [j for j in range(L) if int(x)>>j&1]
def span(s):
    s=sorted(s); 
    if not s: return 0
    gaps=[(s[(i+1)%len(s)]-s[i])%L for i in range(len(s))]
    return L-max(gaps)+1
items=[]
for i,j in zip(*np.nonzero(abs(D)>1e-9)):
    c=label_class(int(w[i]),int(w[j]),L,m)
    if c=='Na_chg':
        A,B=set(occ(w[j])),set(occ(w[i]))
        ch=A^B
        items.append((len(A),abs(D[i,j]),sorted(A),sorted(B),span(ch),span(A|B)))
items.sort(key=lambda x:(x[0],-x[1]))
from collections import defaultdict
best=defaultdict(float); ex={}
for it in items:
    key=(it[0],it[4])
    if it[1]>best[key]: best[key]=it[1]; ex[key]=it
for k in sorted(best): print('N=%d changed-span %d: max %.4f e.g. %s -> %s (total span %d)'%(k[0],k[1],best[k],ex[k][2],ex[k][3],ex[k][5]))
