"""Own rebuild of candidates/r5_pass_capmsg.py from its docstring; compare matrices; BFS move graph on open and
ring chains: is the body-count sequence (cyclic on rings) conserved?  Configuration-level (any amplitudes)."""
import numpy as np, importlib.util, itertools, sys
spec=importlib.util.spec_from_file_location("cm","../../candidates/r5_pass_capmsg.py"); cm=importlib.util.module_from_spec(spec); spec.loader.exec_module(cm)
V,C,D,X=0,1,2,3
def mybond(t,tx,mu,s):
    h=np.zeros((16,16)); I=lambda a,b:4*a+b
    for (p,q,a) in [((C,V),(X,C),-t),((C,X),(V,C),-t),((D,X),(X,D),-tx*s)]:
        h[I(*p),I(*q)]+=a; h[I(*q),I(*p)]+=a
    for a in range(4):
        for b in range(4): h[I(a,b),I(a,b)]+=mu/2*((a==X)+(b==X))
    return h
for args in [(1,1,2,1),(0.3,1.7,5,-1)]:
    print("bond match",args,np.abs(mybond(*args)-cm.bond(*args)).max())
h=mybond(1,1,2,-1); moves={}
for i in range(16):
    for j in range(16):
        if i!=j and abs(h[i,j])>0: moves.setdefault(divmod(j,4),[]).append(divmod(i,4))
def nbrs(c,ring):
    L=len(c); out=[]
    for x in range(L if ring else L-1):
        y=(x+1)%L
        for (a,b) in moves.get((c[x],c[y]),[]):
            d=list(c); d[x]=a; d[y]=b; out.append(tuple(d))
    return out
def label(c,ring):
    # body counts between caps (2j-1,2j) reading from first cap; on ring: canonical rotation of the cyclic multiset sequence
    caps=[i for i,a in enumerate(c) if a==C]
    if ring:
        # inside = gap containing X or D, or no 0; determine pairing by a gap containing 0 (outside)
        L=len(c); seqs=[]
        for st in range(2):
            ks=[]
            for j in range(st,len(caps),2):
                a=caps[j]; b=caps[(j+1)%len(caps)]
                seg=[c[(a+1+u)%L] for u in range((b-a-1)%L)]
                ks.append((sum(1 for v in seg if v==D), sum(1 for v in seg if v==V)))
            outs=[]
            for j in range(1-st,len(caps),2):
                a=caps[j]; b=caps[(j+1)%len(caps)]
                outs+= [c[(a+1+u)%L] for u in range((b-a-1)%L)]
            ks.append(('out',sum(1 for v in outs if v in (X,D))))
            seqs.append(ks)
        # pick pairing whose inside gaps contain no vacuum
        good=[s for s in seqs if all(v==0 for _,v in s)]
        good=[[e for e in s if e[0]!='out'] for s in good]
        if len(good)!=1: return ("ambig",len(good))
        ks=[k for k,_ in good[0]]
        return min(tuple(ks[i:]+ks[:i]) for i in range(len(ks)))
    ks=[]
    for j in range(0,len(caps)-1,2):
        ks.append(sum(1 for v in c[caps[j]:caps[j+1]] if v==D))
    return tuple(ks)
rng=np.random.default_rng(1); bad=0; ncomp=0
for ring in (False,True):
  for L in (9,10,11):
    for trial in range(40):
        # random valid start: objects C D^k C separated by 0s
        while True:
            parts=[]; 
            nobj=rng.integers(1,4)
            for o in range(nobj): parts+= [C]+[D]*int(rng.integers(0,3))+[C]+[V]*int(rng.integers(1,3))
            if len(parts)<=L: break
        c=tuple(parts+[V]*(L-len(parts)))
        lab=label(c,ring); seen={c}; fr=[c]
        while fr:
            nf=[]
            for u in fr:
                for v in nbrs(u,ring):
                    if v not in seen: seen.add(v); nf.append(v)
            fr=nf
        labs={label(u,ring) for u in seen}; ncomp+=1
        if labs!={lab}: bad+=1; print("VIOLATION",ring,L,c,labs)
print("components checked",ncomp,"violations",bad)
