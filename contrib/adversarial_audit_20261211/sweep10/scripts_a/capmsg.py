import itertools, collections, random
R=[("C0","XC"),("0C","CX"),("DX","XD")]
moves={}
for a,b in R: moves.setdefault(a,[]).append(b); moves.setdefault(b,[]).append(a)
def nbrs(w):
    for i in range(len(w)-1):
        for b in moves.get(w[i:i+2],[]): yield w[:i]+b+w[i+2:]
def labels(w):
    # caps paired by order; body count = #D between pair
    idx=[i for i,c in enumerate(w) if c=='C']
    if len(idx)%2: return None
    out=[]
    for p in range(0,len(idx),2):
        seg=w[idx[p]+1:idx[p+1]]
        out.append(seg.count('D'))
    # well-formedness: D and X only inside pairs
    inside=set()
    for p in range(0,len(idx),2): inside|=set(range(idx[p],idx[p+1]+1))
    if any(c in 'DX' and i not in inside for i,c in enumerate(w)): return ('bad',)
    return tuple(out)
def comp(w):
    seen={w};q=[w]
    while q:
        x=q.pop()
        for y in nbrs(x):
            if y not in seen: seen.add(y);q.append(y)
    return seen
bad=0;tot=0;trans=0
for L in [12,13,14]:
  for ks in [(0,1),(1,2),(2,0),(1,1,0),(0,0,0),(2,1)]:
    body=''.join('C'+'D'*k+'C' for k in ks)
    for gaps in itertools.product(range(3),repeat=len(ks)+1):
        w='0'*gaps[0]+''.join('C'+'D'*k+'C'+'0'*g for k,g in zip(ks,gaps[1:]))
        if len(w)>L: continue
        w=w+'0'*(L-len(w))
        S=comp(w);tot+=1
        labs={labels(x) for x in S}
        if labs!={ks}: bad+=1; print("VIOLATION",w,labs)
# translation check for single object
w='000CDDC00000';S=comp(w);print("single k=2 translates:", '0000CDDC0000' in S, '00CDDC000000' in S, "size",len(S))
# malformed sector probe: random words over {0,C,D,X}
random.seed(1);viol=0
for _ in range(3000):
    w=''.join(random.choice('0CDX') for _ in range(9))
    S=comp(w);labs={labels(x) for x in S}
    if len(labs)>1: viol+=1; ex=(w,labs)
print("well-formed configs",tot,"violations",bad,"; random words whose label tuple changes:",viol, ex if viol else '')
