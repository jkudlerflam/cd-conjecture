import sys
cls=[c.split(',') for c in sys.argv[1].split(';')]; f=sys.argv[2]; w1,w2=sys.argv[3],sys.argv[4]
cid={p:i for i,c in enumerate(cls) for p in c}
P=[l.strip() for l in open(f) if l.strip() and l[0] in '0123']
assert P[0]==w1 and P[-1]==w2, (P[0],P[-1])
for x,y in zip(P,P[1:]):
    d=[i for i in range(len(x)) if x[i]!=y[i]]
    assert len(x)==len(y) and d and max(d)-min(d)<=1
    i=min(d); i=min(i,len(x)-2)
    if max(d)==i: pass
    a,b=x[i:i+2],y[i:i+2]
    assert x[:i]==y[:i] and x[i+2:]==y[i+2:] and a in cid and b in cid and cid[a]==cid[b], (x,y)
print('verified', len(P)-1, 'moves')
