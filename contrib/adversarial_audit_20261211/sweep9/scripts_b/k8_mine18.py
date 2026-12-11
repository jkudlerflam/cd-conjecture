import sys, numpy as np, time
sys.path.insert(0,'/home/user/cd-conjecture/contrib/adversarial_audit_20261211/sweep6/scripts_b')
import core
L=int(sys.argv[1]); q=1; t0=time.time()
def H_with(extra):
    H=core.Hdefault(L,q,6)
    for k,lst in extra.items():
        for (lo,hi,ins,outs,amp) in lst: H[k]=H[k]+core.pat(L,amp,lo,hi,ins,outs)
    return H
swap={5:[(-1,6,[0,6],[-1,2,5],1.0),(-2,5,[-2,4],[-1,2,5],1.0)]}
res={}
for name,ex in (('base',{}),('swap',swap)):
    o=core.nested(H_with(ex)); o={'P':o['P'],'P4':o['P4'],'F':o['F'],'S1':o['S1'],'K3':o['K3']}; res[name]=o; import gc; gc.collect(); print(name,'P',len(o['P']),'P4',len(o['P4']),'S1',o['S1'],'K3',o['K3'],time.time()-t0,flush=True)
P4=res['base']['P4']; assert (P4==res['swap']['P4']).all()
idx={int(w):i for i,w in enumerate(P4)}
def st(*s): return idx[sum(1<<(x%L) for x in s)]
for k in (6,):
    D=res['swap']['F'][k-4]-res['base']['F'][k-4]
    print('order',k,'max|F4|',abs(res['swap']['F'][0]).max(),'F5',abs(res['swap']['F'][1]).max())
    print('  exch {0,6}->{2,8}:',D[st(2,8),st(0,6)].real)
    print('  3body {0,4,10}->{-1,5,9}:',D[st(-1,5,9),st(0,4,10)].real, ' reverse/mirror {0,4,10}->{-1,5,11}:',D[st(-1,5,11),st(0,4,10)].real)
    # scan all N=3 -> N=3 elements whose residue content mod 4 changes
    N=np.array([bin(int(w)).count('1') for w in P4]); i3=np.flatnonzero(N==3)
    best=[]
    for j in i3:
        for i in i3:
            v=D[i,j]
            if abs(v)<1e-9 or i==j: continue
            a=core.occ(int(P4[j]),L); b=core.occ(int(P4[i]),L)
            if sorted(x%4 for x in a)!=sorted(x%4 for x in b): best.append((abs(v),a,b))
    best.sort(reverse=True); print('  N3 Na-changing count',len(best),'top',best[:4])
print('time',time.time()-t0)
