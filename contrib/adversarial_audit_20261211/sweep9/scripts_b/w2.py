import itertools, sys
def kd(u,v):
    # min adjacent transpositions turning string u into v (same multiset): greedy stable matching inversion count
    u=list(u); c=0
    for i,ch in enumerate(v):
        j=u.index(ch,i); c+=j-i; u.insert(i,u.pop(j))
    return c
def ok(C):
    for a in C:
        for b in C:
            if a==b: continue
            ab=a+b; ex=kd(ab,b+a); cont=sorted(ab)
            for x in C:
                for y in C:
                    if (x,y) in ((a,b),(b,a)) or sorted(x+y)!=cont: continue
                    if kd(ab,x+y)<=ex: return False
    return True
for s in range(1,6):
    W=[''.join(w) for w in itertools.product('01',repeat=s)]
    best=1
    for k in range(2,len(W)+1):
        found=None
        for C in itertools.combinations(W,k):
            if ok(C): found=C;break
        if found: best=k; ex=found
        else: break
    print(s,best,ex)
# sorted code claim
for s in (4,6,8):
  for k in range(s+1):
    for m in range(k+2,s+1):
      a='0'*k+'1'*(s-k); b='0'*m+'1'*(s-m)
      ex=kd(a+b,b+a); tr=kd(a+b,'0'*(k+1)+'1'*(s-k-1)+'0'*(m-1)+'1'*(s-m+1))
      assert ex==(m-k)*s, (s,k,m,ex); assert tr<=2*s-1,(s,k,m,tr)
print('sorted-code claims ok')
