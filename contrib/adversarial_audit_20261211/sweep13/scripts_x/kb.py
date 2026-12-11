import sys, time
cls=[c.split(',') for c in sys.argv[1].split(';')]; maxlen=int(sys.argv[2]); words=sys.argv[3:]
rules={}
def reduce(w):
    changed=True
    while changed:
        changed=False
        for i in range(len(w)):
            for l in range(2,min(maxlen,len(w)-i)+1):
                s=w[i:i+l]
                if s in rules:
                    w=w[:i]+rules[s]+w[i+l:]; changed=True; break
            if changed: break
    return w
def add(a,b):
    a=reduce(a); b=reduce(b)
    if a==b: return False
    if a<b: a,b=b,a
    rules[a]=b; return True
for c in cls:
    m=min(c)
    for x in c:
        if x!=m: rules[x]=m
t=time.time()
while True:
    new=0
    # interreduce
    for l in list(rules):
        if l not in rules: continue
        r=rules.pop(l); 
        a,b=reduce(l),reduce(r)
        if a!=b:
            if a<b:a,b=b,a
            rules[a]=b
    R=list(rules.items()); pend=[]
    for l1,r1 in R:
        for l2,r2 in R:
            for k in range(1,min(len(l1),len(l2))):
                if l1[-k:]==l2[:k] and len(l1)+len(l2)-k<=maxlen:
                    pend.append((r1+l2[k:], l1[:-k]+r2))
            if len(l2)<len(l1) and l2 in l1[1:-1] if len(l1)>2 else False:
                i=l1.find(l2,1); pend.append((r1, l1[:i]+r2+l1[i+len(l2):]))
    for a,b in pend:
        if add(a,b): new+=1
    print('rules',len(rules),'new',new,'maxrulelen',max(map(len,rules)),round(time.time()-t,1),flush=True)
    if new==0: break
nf=[reduce(w) for w in words]
for w,f in zip(words,nf): print(w,'->',f)
print('EQUAL' if len(set(nf))==1 else 'DIFFER')
