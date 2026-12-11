import itertools, sys
classes=[('10','02'),('20','01'),('30','03'),('13','32'),('31','23'),('11','22')]
adj={}
for cl in classes:
    for a in cl:
        adj.setdefault(a,set()).update(c for c in cl if c!=a)
# invariant check per class at both parities
def inv(w,off):
    A=B=C=0
    for i,ch in enumerate(w):
        p=(i+off)%2
        if ch=='3':C+=1
        elif (ch=='1' and p==0) or (ch=='2' and p==1):A+=1
        elif ch in '12':B+=1
    return (A,B,C)
for cl in classes:
    for off in (0,1):
        assert len({inv(c,off) for c in cl})==1,(cl,off)
print("invariants ok")
def comp(start,L,pbc):
    seen={start};st=[start]
    while st:
        s=st.pop()
        for j in range(L if pbc else L-1):
            k=(j+1)%L
            pair=s[j]+s[k]
            for q in adj.get(pair,()):
                t=list(s);t[j]=q[0];t[k]=q[1];t=''.join(t)
                if t not in seen: seen.add(t);st.append(t)
    return frozenset(seen)
labels=['10','01','30']
for L in (8,10,12):
  for pbc in (False,True):
    reps={}
    bad=0
    for k in range(0,4):
        for ms in itertools.combinations_with_replacement(range(3),k):
            comps=set()
            for perm in set(itertools.permutations(ms)):
                w=''.join(labels[i] for i in perm)
                for shift in (0,2):
                    s=('0'*shift+w).ljust(L,'0')
                    if len(s)>L: continue
                    comps.add(comp(s,L,pbc))
            if len(comps)!=1: bad+=1; print("not one comp",ms)
            reps[ms]=next(iter(comps))
    keys=list(reps)
    merged=[(a,b) for a,b in itertools.combinations(keys,2) if reps[a]==reps[b]]
    print(L,pbc,"contents",len(keys),"bad",bad,"merged",len(merged))
# odd shift: label 10 at odd offset equals B content
print("10 at shift1 same comp as 01 at shift0 (L=8,obc):", comp('0100000'+'0',8,False)==comp('01000000',8,False))
