import numpy as np, itertools
# own SW: states as bit tuples (1=particle=down). H0 energy: sum_b J_b*(z z -1) - sum_j h_j (z_j-1), z=+1 up(empty), -1 particle
L=7
def run(do,de,po,pe,Jo,Je):
    Jb=[(Jo if j%2==0 else Je) for j in range(L-1)]
    dd=[(do if j%2==0 else de) for j in range(L-1)]; pp=[(po if j%2==0 else pe) for j in range(L-1)]
    h=[(Jb[j-1] if j>0 else 0)+(Jb[j] if j<L-1 else 0) for j in range(L)]
    def E0(s):
        z=[1-2*x for x in s]
        return sum(Jb[j]*(z[j]*z[j+1]-1) for j in range(L-1))-sum(h[j]*(z[j]-1) for j in range(L))
    def T(s):  # returns list of (amp, s')  for T|s>
        out=[]
        for j in range(L-1):
            a,b=s[j],s[j+1]
            # d s+_j s-_{j+1}: s- lowers (up->down: creates particle) at j+1, s+ at j removes particle
            if a==1 and b==0: out.append((dd[j],s[:j]+(0,1)+s[j+2:]))
            if a==0 and b==1: out.append((np.conj(dd[j]),s[:j]+(1,0)+s[j+2:]))
            if a==1 and b==1: out.append((pp[j],s[:j]+(0,0)+s[j+2:]))
            if a==0 and b==0: out.append((np.conj(pp[j]),s[:j]+(1,1)+s[j+2:]))
        return out
    vac=(0,)*L
    res={}
    for (i,k) in [(2,4),(3,5)]:
        f=tuple(1 if x in (i,k) else 0 for x in range(L))
        amp=0
        for a1,mid in T(vac):
            if any(mid[j]&mid[j+1] for j in range(L-1)):
                for a2,fin in T(mid):
                    if fin==f: amp+=a2*a1/(0-E0(mid))
        res[(i,k)]=amp
    return res
dl=3/16
for name,args in [('uniform',(dl,dl,1,-1,1,1)),('pe=-0.9',(dl,dl,1,-0.9,1,1)),('pe=-0.8',(dl,dl,1,-0.8,1,1)),
                  ('D0 surface r=0.8',(dl,0.8*dl,1,-0.8,1,1)),('Je=1.2',(dl,dl,1,-1,1,1.2)),
                  ('chiral uniform d=dl e^{0.3i}',(dl*np.exp(0.3j),dl*np.exp(0.3j),1,-1,1,1))]:
    r=run(*args); do,de,po,pe,Jo,Je=args
    print(name,{k:np.round(v,6) for k,v in r.items()},'formula -(po de+pe do)/4J=',np.round(-(po*de+pe*do)/4,6))
